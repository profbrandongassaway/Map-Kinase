import copy
from MapKinase_WebApp.mk_comparison_dividers import COMPARISON_DIVIDERS_JS
from MapKinase_WebApp.mk_ptm_layout import PTM_SHAPE_JS
from MapKinase_WebApp.mk_ptm_tag_layout import PTM_TAG_LAYOUT_JS
from MapKinase_WebApp.mk_appearance_settings import APPEARANCE_STROKE_DEFAULTS
from MapKinase_WebApp.mk_label_color_rules import LABEL_RULE_COLOR_JS
import json
STROKE_DEFAULTS_JSON = json.dumps(APPEARANCE_STROKE_DEFAULTS)
import math
import os
import uuid
from pathlib import Path
from typing import Optional
from shiny import App, ui, render, reactive

try:
    import numpy as _np
except Exception:
    _np = None

SCRIPT_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = SCRIPT_DIR / "output" / "testing_file_001"
DEFAULT_JSON_PATH = Path(
    r"C:\Users\clayt\OneDrive\Desktop\MapKinase\MapKinase_WebApp\hsa04010_pathway_data_20250907_210715.json")


def _find_latest_json(directory: Path) -> Optional[Path]:
    try:
        if not directory.exists():
            return None
        candidates = sorted(
            directory.glob("*_pathway_data*.json"),
            key=lambda p: p.stat().st_mtime,
            reverse=True,
        )
        return candidates[0] if candidates else None
    except OSError:
        return None


def _resolve_json_path() -> Optional[Path]:
    env_path = os.environ.get("MAPKINASE_JSON")
    if env_path:
        env_candidate = Path(env_path).expanduser()
        if env_candidate.exists():
            return env_candidate
    latest = _find_latest_json(OUTPUT_DIR)
    if latest:
        return latest
    if DEFAULT_JSON_PATH.exists():
        return DEFAULT_JSON_PATH
    return None


_json_path_obj = _resolve_json_path()
if _json_path_obj:
    json_file_path = str(_json_path_obj)
    print(f"Loading pathway JSON from: {json_file_path}")
else:
    json_file_path = ""
    print("Warning: No MAPKINASE_JSON provided and no generated pathway JSON found; viewer will start without data.")

def load_json_data():
    try:
        if not os.path.exists(json_file_path):
            return None
        with open(json_file_path, 'r') as f:
            json_data = json.load(f)
        return json_data
    except:
        return None

def save_json_data(json_data):
    try:
        with open(json_file_path, 'w') as f:
            json.dump(json_data, f, indent=4)
    except:
        pass


def _clone_json(payload):
    try:
        return copy.deepcopy(payload)
    except Exception:
        try:
            return json.loads(json.dumps(payload))
        except Exception:
            return payload


def _sanitize_json_payload(value):
    if value is None:
        return None
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, (str, int, bool)):
        return value
    if isinstance(value, dict):
        return {k: _sanitize_json_payload(v) for k, v in value.items()}
    if isinstance(value, (list, tuple, set)):
        return [_sanitize_json_payload(v) for v in value]
    if _np is not None and isinstance(value, _np.generic):
        return _sanitize_json_payload(value.item())
    if isinstance(value, Path):
        return str(value)
    return value


def _safe_json_dumps(payload):
    def _escape_for_script_tag(raw_json: str) -> str:
        # Prevent `</script>` and related HTML parser breakouts when embedding JSON in script tags.
        return (
            raw_json
            .replace("<", "\\u003c")
            .replace(">", "\\u003e")
            .replace("&", "\\u0026")
            .replace("\u2028", "\\u2028")
            .replace("\u2029", "\\u2029")
        )
    try:
        raw = json.dumps(payload, ensure_ascii=True, allow_nan=False)
    except (TypeError, ValueError):
        cleaned = _sanitize_json_payload(payload)
        raw = json.dumps(cleaned, ensure_ascii=True, allow_nan=False)
    return _escape_for_script_tag(raw)


def _build_blank_canvas(catalog_info=None):
    base = {
        'general_data': {'settings': {'show_arrows': True, 'show_text_boxes': True}},
        'protein_data': {},
        'protbox_data': [],
        'groups': [],
        'arrows': [],
        'compound_data': [],
        'text_data': []
    }
    if catalog_info:
        try:
            base['_global_protein_catalog'] = dict(catalog_info)
        except Exception:
            base['_global_protein_catalog'] = catalog_info
    base['_global_metabolite_catalog'] = {}
    return base

_EDGE_LEGEND_TYPE_NAMES = {'arrow': 'Arrow', 'inhibition': 'Inhibitor', 'circle': 'Circle',
                           'binding': 'Binding', 'cleavage': 'Cleavage', 'line': 'Line'}


def edge_legend_entries(arrows):
    """Rows for the edge-type legend sticker, worked out like the viewer's
    getEdgeLegendEntries. Kept with the payload when Data Analysis Mode drops the
    arrows (the background image draws them), so the sticker is still offered."""
    entries, seen = [], set()
    for arrow in arrows or ():
        if not isinstance(arrow, dict) or arrow.get('keyword') == '':
            continue  # '' marks a drawing piece, e.g. the plain half of an elbow connector
        line = str(arrow.get('line') or 'arrow')
        base = line.removeprefix('dashed_')
        if base not in _EDGE_LEGEND_TYPE_NAMES:
            continue
        dashed = line.startswith('dashed_') or arrow.get('dashed') is True
        line = ('dashed_' if dashed else '') + base
        label = str(arrow.get('keyword') or '').strip() or (('Dashed ' if dashed else '') + _EDGE_LEGEND_TYPE_NAMES[base])
        key = (label.lower(), line)
        if key not in seen:
            seen.add(key)
            entries.append({'line': line, 'label': label})
    return entries


def create_pathway_svg(json_data, show_kegg_bg=False):
    if not json_data:
        return ui.div("Error: Could not load JSON data.")
    settings = json_data.get('general_data', {}).get('settings', {})
    viewer_instance_id = uuid.uuid4().hex
    comparison_columns = settings.get('main_columns') or json_data.get('general_data', {}).get('data', {}).get('protein', {}).get('main_columns') or []
    comparison_names = [str(value) for value in comparison_columns if str(value).strip()]
    protein_data = json_data.get('protein_data', {})
    protbox_data = json_data.get('protbox_data', [])
    groups = json_data.get('groups', [])
    arrows = json_data.get('arrows', [])
    compound_data = json_data.get('compound_data', [])
    text_data = json_data.get('text_data', [])
    show_arrows = bool(settings.get('show_arrows', True))
    show_text_boxes = bool(settings.get('show_text_boxes', True))
    catalog_data = {}
    metabolite_catalog_data = {}
    catalog_info = json_data.get('_global_protein_catalog') or {}
    metabolite_catalog_info = json_data.get('_global_metabolite_catalog') or {}
    catalog_path = catalog_info.get('path') or os.environ.get('GLOBAL_PROTEIN_CATALOG_PATH')
    if isinstance(catalog_info, dict) and catalog_info.get('protein_catalog'):
        catalog_data = catalog_info.get('protein_catalog') or {}
    elif catalog_path and os.path.exists(catalog_path):
        try:
            with open(catalog_path, 'r', encoding='utf-8') as catalog_fh:
                catalog_payload = json.load(catalog_fh)
            if isinstance(catalog_payload, dict):
                catalog_data = catalog_payload.get('protein_catalog', {}) or {}
        except Exception as catalog_err:
            print(f"Warning: failed to load global protein catalog from {catalog_path}: {catalog_err}")
    catalog_endpoint = str(json_data.get('_catalog_endpoint') or '')
    if catalog_endpoint and catalog_data:
        # The page carries catalog records only for proteins on this pathway; the
        # search box and add-protein action fetch the others from the session.
        needed = set(protein_data or {})
        for box in protbox_data or []:
            if isinstance(box, dict):
                needed.update(str(uid) for uid in (box.get('proteins') or []) if uid)
                if box.get('selected_uniprot'):
                    needed.add(str(box['selected_uniprot']))
        catalog_data = {uid: catalog_data[uid] for uid in needed if uid in catalog_data}
    if isinstance(metabolite_catalog_info, dict):
        metabolite_catalog_data = metabolite_catalog_info
    if not protbox_data:
        max_x, max_y = 800, 600
    else:
        max_x = max(pb.get('x', 0) + pb.get('width', 0) for pb in protbox_data if pb.get('x') is not None and pb.get('width') is not None) + 50
        max_y = max(pb.get('y', 0) + pb.get('height', 0) for pb in protbox_data if pb.get('y') is not None and pb.get('height') is not None) + 50
        max_x = max(max_x, 800)
        max_y = max(max_y, 600)
    background_size = json_data.get('kegg_bg_size') or {}
    try:
        background_width = float(background_size.get('width', 0) or 0)
        background_height = float(background_size.get('height', 0) or 0)
    except (TypeError, ValueError):
        background_width = 0
        background_height = 0
    if math.isfinite(background_width) and background_width > 0:
        max_x = max(max_x, background_width)
    if math.isfinite(background_height) and background_height > 0:
        max_y = max(max_y, background_height)
    full_width = bool(json_data.get('_full_width_canvas'))
    if full_width:
        # Ensure ample drawing space so objects are not clipped near the bottom of the viewer.
        min_w, min_h = 1200, 900
        max_x = max(max_x, min_w)
        max_y = max(max_y, min_h)
        container_height_px = max(max_y, min_h)
        container_width_style = "100%"
        container_height_style = f"{container_height_px}px"
        canvas_width_style = "100%"
        canvas_height_style = f"{container_height_px}px"
    else:
        container_width_style = f"{max_x + 20}px"
        container_height_style = f"{max_y + 20}px"
        canvas_width_style = f"{max_x}px"
        canvas_height_style = f"{max_y}px"
    initial_viewbox = (0.0, 0.0, float(max_x), float(max_y))
    requested_viewbox = json_data.get('_initial_viewbox')
    if isinstance(requested_viewbox, dict):
        try:
            candidate = tuple(float(requested_viewbox[key]) for key in ('x', 'y', 'width', 'height'))
            if all(math.isfinite(value) for value in candidate) and candidate[2] > 0 and candidate[3] > 0:
                initial_viewbox = candidate
        except (KeyError, TypeError, ValueError):
            pass
    # Embed the full JSON (including any 'kegg_bg_image' and preview settings) for the client
    # The protein catalog goes out once, in its own block below; repeating it here
    # doubled every pathway page (about 5.5 MB for Aldehoff) and the server memory
    # used to send it.
    embedded_data = {key: value for key, value in json_data.items() if key not in ('_global_protein_catalog', '_catalog_endpoint')}
    # Each PTM dataset's per-row source IDs (one per input row) are for the server's
    # provenance; the viewer only counts the datasets.
    general = embedded_data.get('general_data')
    ptm_sets = ((general or {}).get('data') or {}).get('ptm') if isinstance(general, dict) else None
    if isinstance(ptm_sets, list) and any(isinstance(item, dict) and 'source_row_ids' in item for item in ptm_sets):
        embedded_data['general_data'] = {**general, 'data': {**general['data'], 'ptm': [
            {key: value for key, value in item.items() if key not in ('source_row_ids', 'source_row_numbers')}
            if isinstance(item, dict) else item for item in ptm_sets]}}
    data_script = f"""<script type="application/json" id="pathway-data">{_safe_json_dumps(embedded_data)}</script>"""
    catalog_script = f"""<script type="application/json" id="global-protein-catalog">{_safe_json_dumps(catalog_data)}</script>"""
    metabolite_catalog_script = f"""<script type="application/json" id="global-metabolite-catalog">{_safe_json_dumps(metabolite_catalog_data)}</script>"""
    svg_js = f"""
        <script src="https://cdnjs.cloudflare.com/ajax/libs/svg.js/3.2.0/svg.min.js"></script>
    <script>
    (function() {{
    // Keep geometry, selection, and snapshot state local to this viewer.
    // Other mounted tabs run the same script and must not replace it.
    var selectedElement = null, selectedType = null, selectedId = null, selectedProtboxId = null, selectedVisual = null;
    var zoomLevel = 1, minZoom = 0.5, maxZoom = 20;
    var viewBox = {{ x: {initial_viewbox[0]}, y: {initial_viewbox[1]}, width: {initial_viewbox[2]}, height: {initial_viewbox[3]} }};
    var isPanning = false, startPanX = null, startPanY = null, startViewBoxX = null, startViewBoxY = null;
    var arrowHandleGroups = arrowHandleGroups || {{}};
    var snapRadius = 3;
    var AXIS_SNAP_TOLERANCE_DEG = typeof AXIS_SNAP_TOLERANCE_DEG === 'number' ? AXIS_SNAP_TOLERANCE_DEG : 2;
    var AXIS_SNAP_ANGLES = Array.isArray(AXIS_SNAP_ANGLES) ? AXIS_SNAP_ANGLES : [0, 90, 180, 270];
    (function setupGlobalErrorHooks() {{
        if (window.__mkErrorHooksInstalled) return;
        window.__mkErrorHooksInstalled = true;
        const sendErr = (label, err) => {{
            try {{
                const payload = {{
                    label,
                    message: err?.message || String(err),
                    stack: err?.stack || null,
                    time: Date.now()
                }};
                Shiny?.setInputValue('client_error', payload, {{ priority: 'event' }});
                const dbg = document.getElementById('debug_json');
                if (dbg) dbg.textContent = (dbg.textContent || '') + '\\n' + label + ': ' + payload.message;
            }} catch (e) {{ /* ignore */ }}
        }};
        window.addEventListener('error', (ev) => sendErr('window.error', ev?.error || ev));
        window.addEventListener('unhandledrejection', (ev) => sendErr('unhandledrejection', ev?.reason || ev));
    }})(); 
    var protboxMap = protboxMap || {{}};
    var attachments = attachments || {{}};
    var attachedBy = attachedBy || {{}};
    var protboxSnapPoints = protboxSnapPoints || {{}};
    var protboxHandleDists = protboxHandleDists || {{}};
    var protboxLinks = protboxLinks || {{}};
    var shiftKeyDown = typeof shiftKeyDown === 'boolean' ? shiftKeyDown : false;
    var activeDragProtboxId = typeof activeDragProtboxId === 'string' ? activeDragProtboxId : null;
    var protboxSnapEnabled = typeof protboxSnapEnabled === 'boolean' ? protboxSnapEnabled : false;
    var protboxAlignmentSnapEnabled = typeof protboxAlignmentSnapEnabled === 'boolean' ? protboxAlignmentSnapEnabled : false;
    var arrowSideSnapEnabled = typeof arrowSideSnapEnabled === 'boolean' ? arrowSideSnapEnabled : true;
    var TEXT_HIT_PADDING = typeof TEXT_HIT_PADDING === 'number' ? TEXT_HIT_PADDING : 6;
    var labelDefaults = labelDefaults || {{'N1': [-5, -5, 'right'],'N2': [0, -11, 'center'],'N3': [5, -5, 'left'],'S1': [-3, 5, 'right'],'S2': [0, 12, 'center'],'S3': [3, 5, 'left'],'W1': [-3, -2, 'right'],'W2': [-3, 2, 'right'],'E1': [3, -2, 'left'],'E2': [3, 2, 'left']}};
    var anchorMap = anchorMap || {{'left': 'start','center': 'middle','right': 'end'}};
    var mkHistory = typeof mkHistory === 'object' && mkHistory ? mkHistory : null;
    var activeSnapKey = typeof activeSnapKey === 'string' ? activeSnapKey : null;
    var textHandleGroups = textHandleGroups || {{}};
    var activeTextEditorId = typeof activeTextEditorId === 'string' ? activeTextEditorId : null;
    var isTextEditing = typeof isTextEditing === 'boolean' ? isTextEditing : false;
    var rootContainer = document.querySelector('[data-mk-viewer-instance="{viewer_instance_id}"]');
    function getScopedNodeById(id) {{
        return rootContainer ? rootContainer.querySelector(`#${{id}}`) : document.getElementById(id);
    }}
    function getCanvasEl() {{
        return getScopedNodeById('svgCanvas');
    }}
    var proteinCatalog = (function() {{
        try {{
            var catalogNode = getScopedNodeById('global-protein-catalog');
            if (catalogNode) {{
                var parsedPayload = JSON.parse(catalogNode.textContent || '{{}}') || {{}};
                if (typeof parsedPayload === 'object' && !Array.isArray(parsedPayload)) {{
                    return parsedPayload;
                }}
            }}
        }} catch (err) {{
            console.warn('m3: failed to parse global protein catalog', err);
        }}
        return {{}};
    }})();
    // When set, the catalog above holds only this pathway's proteins; the rest of the
    // session's catalog is fetched from this address (search, add protein).
    var catalogEndpoint = {json.dumps(catalog_endpoint)};
    function catalogRequestUrl(params) {{
        var url = new URL(catalogEndpoint, document.baseURI);
        Object.keys(params).forEach(function(key) {{ url.searchParams.set(key, params[key]); }});
        return url.toString();
    }}
    async function fetchCatalogJson(params) {{
        var response = await fetch(catalogRequestUrl(params), {{ credentials: 'same-origin' }});
        if (!response.ok) throw new Error('Catalog request failed (' + response.status + ')');
        return response.json();
    }}
    // Fill proteinCatalog with full records for these proteins before they are used.
    async function prefetchProteinRecords(ids) {{
        if (!catalogEndpoint) return;
        var missing = (ids || []).map(String).filter(function(uid) {{ return uid && !proteinCatalog[uid]; }});
        if (!missing.length) return;
        var payload = await fetchCatalogJson({{ op: 'records', ids: missing.join(',') }});
        Object.assign(proteinCatalog, (payload && payload.records) || {{}});
    }}
    var metaboliteCatalog = (function() {{
        try {{
            var catalogNode = getScopedNodeById('global-metabolite-catalog');
            if (catalogNode) {{
                var parsedPayload = JSON.parse(catalogNode.textContent || '{{}}') || {{}};
                if (typeof parsedPayload === 'object' && !Array.isArray(parsedPayload)) {{
                    return parsedPayload;
                }}
            }}
        }} catch (err) {{
            console.warn('m3: failed to parse global metabolite catalog', err);
        }}
        return {{}};
    }})();
    // Pick the first unoccupied PTM snap point for a protbox
    var ptmSnapRadius = 12;
    var currentSelected = currentSelected || {{}};
    function initializeSvg() {{
            const container = rootContainer || document.querySelector('.svg-container');
            const canvas = getCanvasEl();
            if (!container || !canvas) return;
            if (container.__mkTooltipPinKeyHandler) document.removeEventListener('keydown', container.__mkTooltipPinKeyHandler);
            container.querySelectorAll('.mk-pinned-tooltip').forEach(node => node.remove());
            if (container.__mkPtmOverflowObserver) container.__mkPtmOverflowObserver.disconnect();
            if (container.__mkBadgeLayerObserver) container.__mkBadgeLayerObserver.disconnect();
            container.__mkRefreshPtmOverflowIndicators = null;
            while (canvas.firstChild) {{canvas.removeChild(canvas.firstChild);}}
            // Reset client-side caches so switching pathways/modes doesn't keep stale geometry data
            selectedElement = null;
            selectedType = null;
            selectedId = null;
            selectedProtboxId = null;
            selectedVisual = null;
            protboxMap = {{}};
            attachments = {{}};
            arrowHandleGroups = {{}};
            protboxSnapPoints = {{}};
            protboxHandleDists = {{}};
            protboxLinks = {{}};
            autoConnectSelectedProtboxes = null;
            autoConnectSelectedProtboxesShortest = null;
            shiftKeyDown = false;
            activeDragProtboxId = null;
            currentSelected = {{}};
            // If a pathway background image exists in the JSON and preview is enabled, embed it into the SVG
            try {{
                const showBg = {str(show_kegg_bg).lower()};
                const dataPreview = null;
                if (showBg) {{
                    // data will be parsed below; we'll operate after parsing
                }}
            }} catch (e) {{ console.log('bg pre-check failed', e); }}
            const draw = SVG().addTo(canvas).size({max_x}, {max_y}).viewbox(viewBox.x, viewBox.y, viewBox.width, viewBox.height);
            {COMPARISON_DIVIDERS_JS}
            window.mkComparisonDividers.watch(draw.node);
            const fullWidthCanvas = {str(full_width).lower()};
            const syncSvgCanvasSize = () => {{
                const canvasEl = getCanvasEl();
                if (!canvasEl) return;
                try {{
                    if (fullWidthCanvas) {{
                        const nextWidth = Math.max(canvasEl.clientWidth || 0, 1);
                        const nextHeight = Math.max(canvasEl.clientHeight || 0, 1);
                        draw.size(nextWidth, nextHeight);
                        draw.attr({{ preserveAspectRatio: 'xMidYMid meet' }});
                    }} else {{
                        draw.size({max_x}, {max_y});
                        draw.attr({{ preserveAspectRatio: 'xMidYMid meet' }});
                    }}
                    draw.viewbox(viewBox.x, viewBox.y, viewBox.width, viewBox.height);
                }} catch (resizeErr) {{
                    console.log('svg resize sync failed', resizeErr);
                }}
            }};
            const defaultPtmPositionPriority = ['N1','N3','S1','S3','W1','E1','W2','E2','N2','S2'];
            {PTM_SHAPE_JS}
            {PTM_TAG_LAYOUT_JS}
            const ksPtmPositionPriority = ['W1','W2','E1','E2','N1','S1','N2','S2','N3','S3'];
            let ptmPositionPriority = defaultPtmPositionPriority;
            let prioritizedPtmPositions = ptmPositionPriority.slice(0, 4);
            let blockedTemporalPtmPositions = new Set();
            const isBlockedPtmPosition = (key) => blockedTemporalPtmPositions.has(String(key || '').toUpperCase());
            // While the pathway loads with protein number badges on, keep automatic PTMs off W1
            // on badged protboxes: the badge sits on the box's top-left corner. Cleared once loading finishes.
            const badgeCheckboxAtLoad = container.closest('.tab-pane')?.querySelector('input[id$="_viewer_toggle_multiProteins"]') ||
                document.querySelector('input[id$="_viewer_toggle_multiProteins"]');
            let badgeSlotGuardActive = !!(badgeCheckboxAtLoad && badgeCheckboxAtLoad.checked);
            const badgedProtboxIds = new Set();
            const isBadgeGuardedPtmPosition = (protboxId, key) => badgeSlotGuardActive &&
                String(key || '').toUpperCase() === 'W1' && badgedProtboxIds.has(String(protboxId));
            const isAutomaticPtmPositionBlockedIgnoringBadge = (protboxId, key) => isBlockedPtmPosition(key) ||
                (findProtboxById(protboxId)?.blocked_ptm_positions || []).includes(String(key || '').toUpperCase());
            const isAutomaticPtmPositionBlocked = (protboxId, key) => isAutomaticPtmPositionBlockedIgnoringBadge(protboxId, key) ||
                isBadgeGuardedPtmPosition(protboxId, key);
            const filterBlockedPtmPositions = (order) => Array.isArray(order) ? order.filter((key) => !isBlockedPtmPosition(key)) : [];
            const buildProtboxSnapMap = (pbX, pbY, width, height, spacing) => {{
              return {{
                'N1': {{ x: pbX + width * 0.2, y: pbY - spacing }},
                'N2': {{ x: pbX + width * 0.5, y: pbY - spacing }},
                'N3': {{ x: pbX + width * 0.8, y: pbY - spacing }},
                'S1': {{ x: pbX + width * 0.2, y: pbY + height + spacing }},
                'S2': {{ x: pbX + width * 0.5, y: pbY + height + spacing }},
                'S3': {{ x: pbX + width * 0.8, y: pbY + height + spacing }},
                'W1': {{ x: pbX - spacing, y: pbY + height * 0.33 - 2 }},
                'W2': {{ x: pbX - spacing, y: pbY + height * 0.66 + 2 }},
                'E1': {{ x: pbX + width + spacing, y: pbY + height * 0.33 - 2 }},
                'E2': {{ x: pbX + width + spacing, y: pbY + height * 0.66 + 2 }},
              }};
            }};
            const updateProtboxSnapPoints = (id, x, y, width, height) => {{
                const points = buildProtboxSnapMap(x, y, width, height, settings.ptm_circle_spacing || 4);
                protboxSnapPoints[id] = points;
                for (const {{element}} of elementGroups[id] || []) {{
                    if (element.attr('data-type') !== 'ptm-snap-circle') continue;
                    const point = points[element.attr('data-pos-key')];
                    element.cx(point.x).cy(point.y);
                }}
                return points;
            }};
            const getBlockedPtmReplacementOrder = (blockedKey) => {{
              const key = String(blockedKey || '').toUpperCase();
              if (key === 'N2') return ['N1', 'N3'];
              if (key === 'S2') return ['S1', 'S3'];
              return [];
            }};
            const collectOccupiedSnapKeys = (protboxId, extraOccupied = null) => {{
              const occupied = new Set();
              const ptms = draw.find(`[data-type="ptm-shape"][data-protbox-id="${{protboxId}}"]`);
              for (let i = 0; i < ptms.length; i++) {{
                const key = String(ptms[i].attr && ptms[i].attr('data-pos-key') || '').toUpperCase();
                if (key) occupied.add(key);
              }}
              if (extraOccupied) {{
                for (const key of extraOccupied) {{
                  const normalized = String(key || '').toUpperCase();
                  if (normalized) occupied.add(normalized);
                }}
              }}
              return occupied;
            }};
            const pickFreeSnap = (protboxId, radius = ptmSnapRadius, preferredOrder = [], extraOccupied = null) => {{
              const snaps = protboxSnapPoints[protboxId];
              if (!snaps) return null;

              // All PTM shapes already attached to this protbox
              const ptms = draw.find(`[data-type="ptm-shape"][data-protbox-id="${{protboxId}}"]`);
            
              const occupied = collectOccupiedSnapKeys(protboxId, extraOccupied);
              for (const key in snaps) {{
                const sp = snaps[key];
                for (let i = 0; i < ptms.length; i++) {{
                  const el = ptms[i];
                  const isCircle = el.type === 'circle';
                  const width = parseFloat(el.width ? el.width() : 0) || 0;
                  const height = parseFloat(el.height ? el.height() : 0) || 0;
                  const x = parseFloat(isCircle ? el.cx() : ((el.x() || 0) + (width / 2)));
                  const y = parseFloat(isCircle ? el.cy() : ((el.y() || 0) + (height / 2)));
                  const d = Math.hypot(x - sp.x, y - sp.y);
                  if (d <= radius) {{ occupied.add(key); break; }}
                }}
              }}

              // Preferred order (tweak if you like)
              const order = [...preferredOrder, ...ptmPositionPriority].map((key) => String(key || '').toUpperCase()).filter((key, idx, arr) => key && arr.indexOf(key) === idx);
              for (const key of order) {{
                if (snaps[key] && !occupied.has(key) && !isAutomaticPtmPositionBlocked(protboxId, key)) {{
                  return {{ key, x: snaps[key].x, y: snaps[key].y }};
                }}
              }}
              return null;
            }};
            let data = null;
            try {{
                data = JSON.parse(getScopedNodeById('pathway-data').textContent);
            }} catch (parseErr) {{
                console.error('m3: failed to parse pathway JSON', parseErr);
                const dbg = document.getElementById('debug_json');
                if (dbg) dbg.textContent = 'Client init error: failed to parse pathway JSON (' + (parseErr?.message || parseErr) + ')';
                return;
            }}
            let __mkPersistKey = '';
            let __mkPersistToken = '__no_token__';
            try {{
                const persistKey = data && data._bookmark_key;
                if (persistKey) {{
                    __mkPersistKey = String(persistKey);
                    window.__mkPersisted = window.__mkPersisted || {{}};
                    const incomingTokenRaw = data && data._persist_token;
                    const incomingToken = (incomingTokenRaw === undefined || incomingTokenRaw === null || incomingTokenRaw === '')
                        ? '__no_token__'
                        : String(incomingTokenRaw);
                    __mkPersistToken = incomingToken;
                    let bucket = window.__mkPersisted[persistKey];
                    if (bucket && typeof bucket === 'object' && !bucket.__mkTokenBucket) {{
                        const legacyTokenRaw = bucket && bucket._persist_token;
                        const legacyToken = (legacyTokenRaw === undefined || legacyTokenRaw === null || legacyTokenRaw === '')
                            ? '__no_token__'
                            : String(legacyTokenRaw);
                        const legacyVariants = {{}};
                        legacyVariants[legacyToken] = bucket;
                        bucket = {{
                            __mkTokenBucket: true,
                            variants: legacyVariants,
                            activeToken: legacyToken
                        }};
                        window.__mkPersisted[persistKey] = bucket;
                    }}
                    if (!bucket || typeof bucket !== 'object') {{
                        bucket = {{
                            __mkTokenBucket: true,
                            variants: {{}},
                            activeToken: null
                        }};
                        window.__mkPersisted[persistKey] = bucket;
                    }}
                    if (!bucket.variants || typeof bucket.variants !== 'object') {{
                        bucket.variants = {{}};
                    }}
                    const cached = bucket.variants[incomingToken];
                    if (cached && typeof cached === 'object') {{
                        const incomingSettings = (data.general_data && data.general_data.settings) || {{}};
                        const cachedSettings = (cached.general_data && cached.general_data.settings) || {{}};
                        cached.general_data = cached.general_data || {{}};
                        cached.general_data.settings = Object.assign({{}}, cachedSettings, incomingSettings);
                        // Foreground edit snapshots omit these server-supplied
                        // background fields. Restore them when a tab remounts.
                        ['kegg_bg_image', 'kegg_bg_size', '_kegg_preview'].forEach((key) => {{
                            if (Object.prototype.hasOwnProperty.call(data, key)) cached[key] = data[key];
                        }});
                        cached._active_fc_index = data._active_fc_index || cached._active_fc_index || 1;
                        if (data._color_preview_override) {{
                            cached._color_preview_override = data._color_preview_override;
                        }}
                        data = cached;
                    }} else {{
                        bucket.variants[incomingToken] = data;
                    }}
                    if (incomingToken !== '__no_token__') {{
                        bucket.activeToken = incomingToken;
                    }} else if (!bucket.activeToken) {{
                        bucket.activeToken = '__no_token__';
                    }}
                }}
            }} catch (persistErr) {{
                console.log('m3: persistence merge failed', persistErr);
            }}
            const bookmarkKey = (data && data._bookmark_key ? String(data._bookmark_key).toLowerCase() : '');
            const viewerSettings = (data && data.general_data && data.general_data.settings) ? data.general_data.settings : {{}};
            const comparisonNames = {_safe_json_dumps(comparison_names)};
            blockedTemporalPtmPositions = Boolean(viewerSettings.temporal_mode) ? new Set(['N2', 'S2']) : new Set();
            ptmPositionPriority = filterBlockedPtmPositions(bookmarkKey === 'ks' ? ksPtmPositionPriority : defaultPtmPositionPriority);
            prioritizedPtmPositions = ptmPositionPriority.slice(0, 4);
            const preview = Object.assign({{}}, data._kegg_preview || {{}});
            const settingsBgScale = Number(viewerSettings.bg_scale);
            const settingsBgOffsetX = Number(viewerSettings.bg_offset_x);
            const settingsBgOffsetY = Number(viewerSettings.bg_offset_y);
            if (Number.isFinite(settingsBgScale)) preview.scale = settingsBgScale;
            if (Number.isFinite(settingsBgOffsetX)) preview.offset_x = settingsBgOffsetX;
            if (Number.isFinite(settingsBgOffsetY)) preview.offset_y = settingsBgOffsetY;
            // Keep background offsets configurable; foreground layers stay unshifted so all elements align.
            const fgOffsetX = 0;
            const fgOffsetY = 0;
            const applyBackgroundPreview = (previewOverride = null) => {{
                const activePreview = Object.assign({{}}, previewOverride || preview);
                const activeOffxVal = Number(activePreview.offset_x);
                const activeOffyVal = Number(activePreview.offset_y);
                const activeOffx = Number.isFinite(activeOffxVal) ? activeOffxVal : 0;
                const activeOffy = Number.isFinite(activeOffyVal) ? activeOffyVal : 0;
                try {{
                    const existingBg = draw.findOne('image[data-kegg-bg="1"]');
                    if (data && data.kegg_bg_image && activePreview && activePreview.show) {{
                        const opacity = typeof activePreview.opacity === 'number' ? activePreview.opacity : 0.9;
                        const size = data.kegg_bg_size || {{}};
                        const fw = Number(size.width);
                        const fh = Number(size.height);
                        const hasFallbackSize = Number.isFinite(fw) && fw > 0 && Number.isFinite(fh) && fh > 0;
                        const fallbackSize = hasFallbackSize ? {{ width: fw, height: fh }} : null;
                        const vectorBackground = String(data.kegg_bg_image || '').toLowerCase().startsWith('data:image/svg+xml');
                        try {{
                            const scale = typeof activePreview.scale === 'number' ? activePreview.scale : 1.0;
                            console.log('m3: embedding/updating kegg bg image (canvas)', {max_x}, {max_y}, 'scale', scale, 'offsets', activeOffx, activeOffy, 'opacity', opacity);
                            const targetScale = Number.isFinite(scale) ? scale : 1;
                            let imgEl = existingBg;
                            const applySizing = (element, naturalWidth, naturalHeight) => {{
                                // The SVG's width/height may describe a thumbnail; its
                                // viewBox (supplied as kegg_bg_size) matches GPML nodes.
                                const baseWidth = (vectorBackground && fallbackSize ? fallbackSize.width : null) || Number(naturalWidth) || (fallbackSize ? fallbackSize.width : null) || Number(element.width()) || {max_x};
                                const baseHeight = (vectorBackground && fallbackSize ? fallbackSize.height : null) || Number(naturalHeight) || (fallbackSize ? fallbackSize.height : null) || Number(element.height()) || {max_y};
                                const width = baseWidth * targetScale;
                                const height = baseHeight * targetScale;
                                console.log('m3: applySizing offsets', activeOffx, activeOffy, 'width/height', width, height);
                                try {{ element.size(width, height); element.move(activeOffx, activeOffy).opacity(opacity); }} catch (uerr) {{ console.log('update bg sizing failed', uerr); }}
                                try {{ element.node.style.pointerEvents = 'none'; }} catch (pe) {{ /* ignore */ }}
                                try {{ element.attr({{ preserveAspectRatio: 'xMidYMid meet', 'data-natural-width': baseWidth, 'data-natural-height': baseHeight }}); }} catch (pa) {{ /* ignore */ }}
                                element.back();
                            }};
                            if (imgEl) {{
                                const existingWidth = parseFloat(imgEl.attr('data-natural-width'));
                                const existingHeight = parseFloat(imgEl.attr('data-natural-height'));
                                const naturalWidth = Number.isFinite(existingWidth) ? existingWidth : (fallbackSize ? fallbackSize.width : Number(imgEl.width()));
                                const naturalHeight = Number.isFinite(existingHeight) ? existingHeight : (fallbackSize ? fallbackSize.height : Number(imgEl.height()));
                                applySizing(imgEl, naturalWidth, naturalHeight);
                                console.log('m3: updated existing kegg bg image');
                            }} else {{
                                // SVG.js 3 accepts the load callback in image();
                                // the old loaded() API leaves this image at zero size.
                                imgEl = draw.image(data.kegg_bg_image, function(event) {{
                                    const loader = event && event.target;
                                    const candidateWidth = Number(loader && loader.width);
                                    const candidateHeight = Number(loader && loader.height);
                                    const naturalWidth = Number.isFinite(candidateWidth) && candidateWidth > 0 ? candidateWidth : (fallbackSize ? fallbackSize.width : Number(imgEl.width()) || {max_x});
                                    const naturalHeight = Number.isFinite(candidateHeight) && candidateHeight > 0 ? candidateHeight : (fallbackSize ? fallbackSize.height : Number(imgEl.height()) || {max_y});
                                    applySizing(this, naturalWidth, naturalHeight);
                                    console.log('m3: kegg bg image embedded');
                                }});
                                try {{ imgEl.attr({{ 'data-kegg-bg': '1' }}); }} catch (aerr) {{ /* ignore */ }}
                                if (fallbackSize) applySizing(imgEl, fallbackSize.width, fallbackSize.height);
                            }}
                        }} catch (eimg) {{
                            console.log('embedding/updating bg image failed', eimg);
                        }}
                    }} else if (existingBg) {{
                        try {{
                            existingBg.remove();
                            console.log('m3: removed existing kegg bg image because preview is off');
                        }} catch (rerr) {{
                            console.log('failed to remove existing bg', rerr);
                        }}
                    }}
                }} catch (e) {{
                    console.log('bg embed check failed', e);
                }}
            }};
            applyBackgroundPreview();
            // Client-side diagnostic: write protbox count into the debug area and console
            try {{
                const dbgEl = document.getElementById('debug_json');
                const protCount = (data && data.protbox_data) ? data.protbox_data.length : 0;
                if (dbgEl) dbgEl.textContent = 'Client protbox count: ' + protCount;
                console.log('m3 client: protbox count =', protCount);
            }} catch (dbgErr) {{
                console.log('m3 client debug write failed', dbgErr);
            }}
            const {{ 
              protbox_data: protBoxes, 
              protein_data: proteinData, 
              groups, 
              arrows, 
              compound_data: compounds = [], 
              text_data: textBlocks = [],   
              general_data: {{ settings = {{}} }} 
            }} = data;
            const proteinForProtbox = (id, accession) => {{
                const placeholder = proteinData[`unknown_${{id}}`];
                return proteinData[accession] || (placeholder?.ptm_only_protein ? placeholder : {{}});
            }};
            const buildExportSnapshot = () => {{
                const exportProtboxes = Array.isArray(protBoxes) ? protBoxes.map(pb => {{
                    if (!pb || typeof pb !== 'object') return pb;
                    let clone = null;
                    try {{
                        clone = JSON.parse(JSON.stringify(pb));
                    }} catch (err) {{
                        clone = Object.assign({{}}, pb);
                    }}
                    const pid = normalizeProtboxId(clone.protbox_id);
                    const mapEntry = (pid && protboxMap && protboxMap[pid]) ? protboxMap[pid] : null;
                    const rect = draw.findOne(`[data-type="prot-box"][data-id="${{clone.protbox_id}}"]`);
                    if (mapEntry) {{
                        // Save the base rectangle so a saved appearance can resize it once on reload.
                        const original = rect?.node.dataset;
                        clone.width = Number(original?.mkAppearanceOriginalwidth || mapEntry.width);
                        clone.height = Number(original?.mkAppearanceOriginalheight || mapEntry.height);
                        clone.x = mapEntry.x + (mapEntry.width - clone.width) / 2;
                        clone.y = mapEntry.y + (mapEntry.height - clone.height) / 2;
                    }}
                    const selected = (currentSelected && (currentSelected[clone.protbox_id] || currentSelected[pid])) || null;
                    if (selected) clone.selected_uniprot = selected;
                    const uid = clone.selected_uniprot || clone.proteins?.[0];
                    if (uid && rect) {{
                        const spacing = settings.ptm_circle_spacing || 4;
                        const basePoints = buildProtboxSnapMap(clone.x, clone.y, clone.width, clone.height, spacing);
                        const visualPoints = protboxSnapPoints[pid] || {{}};
                        const layout = {{version:1,enabled:clone.ptm_layout?.enabled !== false,placements:[],hidden_ranks:[]}};
                        Object.keys(proteinData[uid]?.PTMs || {{}}).forEach((key,rank) => {{
                            const override = getPtmOverride(clone.protbox_id,uid,key);
                            if (override?.hidden === true && !override.layout_omitted) layout.hidden_ranks.push(rank);
                            const saved = capturePtmSnapshot(clone.protbox_id,{{uniprot:uid,ptmKey:key}});
                            if (!saved?.shape) return;
                            layout.enabled = true;
                            const slot = saved.shape.posKey || null;
                            const basePoint = basePoints[slot], visualPoint = visualPoints[slot];
                            const dx = basePoint && visualPoint ? basePoint.x - visualPoint.x : 0;
                            const dy = basePoint && visualPoint ? basePoint.y - visualPoint.y : 0;
                            const x = saved.shape.x + dx, y = saved.shape.y + dy;
                            clone.ptm_overrides = clone.ptm_overrides || {{}};
                            clone.ptm_overrides[uid] = clone.ptm_overrides[uid] || {{}};
                            const savedOverride = Object.assign({{}}, clone.ptm_overrides[uid][key] || override || {{}}, {{
                                shape_x:x, shape_y:y, ptm_position:slot,
                                placement_automatic:(override?.placement_automatic !== false), coordinate_space:'viewer'
                            }});
                            if (saved.label) Object.assign(savedOverride, {{label_x:saved.label.x+dx,label_y:saved.label.y+dy,label_centering:saved.label.center}});
                            if (saved.symbol) Object.assign(savedOverride, {{symbol_x:saved.symbol.x+dx,symbol_y:saved.symbol.y+dy}});
                            clone.ptm_overrides[uid][key] = savedOverride;
                            const entry = {{rank,dx:x-rect.cx(),dy:y-rect.cy(),slot}};
                            if (saved.label) {{
                                const label = draw.findOne(`[data-id="${{ptmElementId(clone.protbox_id,uid,key,'label')}}"]`);
                                Object.assign(entry,{{label_dx:Number(label.attr('x'))-saved.shape.x,label_dy:Number(label.attr('y'))-saved.shape.y,label_centering:saved.label.center,label_anchor:true}});
                            }}
                            if (saved.symbol) {{
                                const symbol = draw.findOne(`[data-id="${{ptmElementId(clone.protbox_id,uid,key,'symbol')}}"]`);
                                const text = String(symbol.type).toLowerCase() === 'text';
                                Object.assign(entry,{{symbol_dx:(text ? Number(symbol.attr('x')) : saved.symbol.x)-saved.shape.x,symbol_dy:(text ? Number(symbol.attr('y')) : saved.symbol.y)-saved.shape.y,symbol_anchor:text}});
                            }}
                            layout.placements.push(entry);
                        }});
                        clone.ptm_layout = layout;
                    }}
                    return clone;
                }}) : protBoxes;
                const snapshotSettings = Object.assign({{}}, settings || {{}});
                const committedAppearance = window.__mkAppearanceCommitted && window.__mkAppearanceCommitted[exportKey];
                if (committedAppearance && typeof committedAppearance === 'object') {{
                    snapshotSettings.appearance_overrides = Object.assign(
                        {{}},
                        snapshotSettings.appearance_overrides || {{}},
                        {{ [exportKey]: Object.assign({{}}, committedAppearance) }}
                    );
                }}
                const snapshot = {{
                    _bookmark_key: exportKey,
                    general_data: {{ settings: snapshotSettings }},
                    protbox_data: exportProtboxes,
                    protein_data: proteinData,
                    groups,
                    arrows,
                    compound_data: compounds,
                    text_data: textBlocks
                }};
                try {{
                    return JSON.parse(JSON.stringify(snapshot));
                }} catch (err) {{
                    return snapshot;
                }}
            }};
            const exportKey = bookmarkKey || 'default';
            try {{
                window.__mkResizeObservers = window.__mkResizeObservers || {{}};
                if (window.__mkResizeObservers[exportKey]) {{
                    try {{ window.__mkResizeObservers[exportKey].disconnect(); }} catch (disconnectErr) {{ /* ignore */ }}
                }}
                const canvasEl = getCanvasEl();
                if (canvasEl && typeof ResizeObserver !== 'undefined') {{
                    const observer = new ResizeObserver(() => {{
                        window.requestAnimationFrame(syncSvgCanvasSize);
                    }});
                    observer.observe(canvasEl);
                    window.__mkResizeObservers[exportKey] = observer;
                }}
                if (!window.__mkFullscreenResizeBound) {{
                    window.__mkFullscreenResizeBound = true;
                    window.addEventListener('resize', () => window.requestAnimationFrame(() => {{
                        Object.keys(window.__mkViewerControls || {{}}).forEach((key) => {{
                            const api = window.__mkViewerControls[key];
                            if (api && typeof api.syncCanvasSize === 'function') api.syncCanvasSize();
                        }});
                    }}));
                    document.addEventListener('fullscreenchange', () => window.requestAnimationFrame(() => {{
                        Object.keys(window.__mkViewerControls || {{}}).forEach((key) => {{
                            const api = window.__mkViewerControls[key];
                            if (api && typeof api.syncCanvasSize === 'function') api.syncCanvasSize();
                        }});
                    }}));
                }}
                if (!window.__mkTabViewerRefreshBound) {{
                    window.__mkTabViewerRefreshBound = true;
                    const refreshVisibleViewers = () => {{
                        Object.keys(window.__mkViewerControls || {{}}).forEach((key) => {{
                            const api = window.__mkViewerControls[key];
                            if (api && typeof api.refreshLayout === 'function') api.refreshLayout();
                        }});
                    }};
                    document.addEventListener('shown.bs.tab', () => {{
                        window.requestAnimationFrame(() => window.requestAnimationFrame(refreshVisibleViewers));
                        window.setTimeout(refreshVisibleViewers, 150);
                    }});
                }}
            }} catch (observerErr) {{
                console.log('svg resize observer setup failed', observerErr);
            }}
            window.__mkExportSnapshotMap = window.__mkExportSnapshotMap || {{}};
            window.__mkExportSnapshotMap[exportKey] = buildExportSnapshot;
            // Download Diagram window (mk_export_studio.js): page/content bounds and cropped exports.
            const m3ExportExclude = '[data-type="legend-resize"],[data-type="legend-outline"],[data-type="handle-line"],[data-type="text-resize"],.text-resize-handle';
            window.__mkExportSourceMap = window.__mkExportSourceMap || {{}};
            window.__mkExportSourceMap[exportKey] = {{
                svg: draw.node,
                isLive: () => draw.node.isConnected && draw.node.getClientRects().length > 0,
                prepare: () => {{ try {{ deselectElement(); }} catch (_) {{}} }},
                getBounds: () => ({{
                    page: {{ x: 0, y: 0, width: {max_x}, height: {max_y} }},
                    content: window.mkExportPipeline ? window.mkExportPipeline.contentBounds(draw.node, m3ExportExclude) : null,
                    view: {{ x: viewBox.x, y: viewBox.y, width: viewBox.width, height: viewBox.height }},
                }}),
                buildSvg: (options) => window.mkExportPipeline
                    ? window.mkExportPipeline.serializeSvg(draw.node, Object.assign({{}}, options || {{}}, {{ exclude: m3ExportExclude }}))
                    : null,
                // The appearance settings drawn right now (for the version & settings stamp).
                getAppearance: () => Object.assign({{}}, activeAppearance),
                viewer: 'svg',
            }};
            const persistSnapshotToCache = () => {{
                try {{
                    if (!__mkPersistKey) return;
                    window.__mkPersisted = window.__mkPersisted || {{}};
                    let bucket = window.__mkPersisted[__mkPersistKey];
                    if (bucket && typeof bucket === 'object' && !bucket.__mkTokenBucket) {{
                        const legacyTokenRaw = bucket && bucket._persist_token;
                        const legacyToken = (legacyTokenRaw === undefined || legacyTokenRaw === null || legacyTokenRaw === '')
                            ? '__no_token__'
                            : String(legacyTokenRaw);
                        const legacyVariants = {{}};
                        legacyVariants[legacyToken] = bucket;
                        bucket = {{
                            __mkTokenBucket: true,
                            variants: legacyVariants,
                            activeToken: legacyToken
                        }};
                        window.__mkPersisted[__mkPersistKey] = bucket;
                    }}
                    if (!bucket || typeof bucket !== 'object') {{
                        bucket = {{
                            __mkTokenBucket: true,
                            variants: {{}},
                            activeToken: null
                        }};
                        window.__mkPersisted[__mkPersistKey] = bucket;
                    }}
                    if (!bucket.variants || typeof bucket.variants !== 'object') {{
                        bucket.variants = {{}};
                    }}
                    const snapshot = buildExportSnapshot();
                    if (!snapshot || typeof snapshot !== 'object') return;
                    // Keep renderer metadata (including the background) alongside
                    // the edited foreground snapshot used when returning to a tab.
                    const merged = Object.assign({{}}, data, snapshot, {{
                        _bookmark_key: __mkPersistKey,
                        _persist_token: (__mkPersistToken === '__no_token__' ? '' : __mkPersistToken)
                    }});
                    bucket.variants[__mkPersistToken] = merged;
                    bucket.activeToken = __mkPersistToken;
                }} catch (persistSyncErr) {{
                    console.log('m3: persist snapshot sync failed', persistSyncErr);
                }}
            }};
            document.addEventListener('hide.bs.tab', () => {{
                const canvasEl = getCanvasEl();
                const activePane = canvasEl && canvasEl.closest('.tab-pane.active');
                if (!activePane) return;
                // Capture before Shiny suspends this hidden viewer output.
                persistSnapshotToCache();
                if (!window.Shiny || typeof Shiny.setInputValue !== 'function' || !__mkPersistKey) return;
                const snapshot = buildExportSnapshot();
                if (!snapshot || typeof snapshot !== 'object') return;
                Shiny.setInputValue('viewer_tab_snapshot', {{
                    prefix: __mkPersistKey,
                    persist_token: (__mkPersistToken === '__no_token__' ? '' : __mkPersistToken),
                    payload: snapshot,
                    ts: Date.now()
                }}, {{ priority: 'event' }});
            }});
            persistSnapshotToCache();
            document.addEventListener('mk-viewer-history-state', (evt) => {{
                const key = (evt && evt.detail && evt.detail.key) ? String(evt.detail.key).toLowerCase() : '';
                if (key === exportKey) {{
                    persistSnapshotToCache();
                }}
            }});
            if (window.Shiny && Shiny.addCustomMessageHandler && !window.__mkExportHandlerInstalled) {{
                window.__mkExportHandlerInstalled = true;
                Shiny.addCustomMessageHandler('request_export_snapshot', function(msg) {{
                    const key = (msg && msg.prefix ? String(msg.prefix).toLowerCase() : '');
                    const snapshotFn = (window.__mkExportSnapshotMap && window.__mkExportSnapshotMap[key]) || buildExportSnapshot;
                    const payload = snapshotFn();
                    const prefix = msg && msg.prefix ? msg.prefix : '';
                    Shiny.setInputValue('export_snapshot', {{ prefix, payload, ts: Date.now() }}, {{ priority: 'event' }});
                }});
            }}
            protBoxes.forEach(pb => {{
                if (!pb || typeof pb !== 'object') {{
                    return;
                }}
                if (!pb.ptm_overrides || typeof pb.ptm_overrides !== 'object') {{
                    pb.ptm_overrides = {{}};
                }}
            }});
            const showArrows = {str(show_arrows).lower()};
            // Edge-type legend rows kept from the pathway's arrows when Data Analysis Mode removed them.
            const pathwayEdgeLegendEntries = {json.dumps(json_data.get('edge_legend_entries') or [])};
            const showTextBoxes = {str(show_text_boxes).lower()};
            const debugMode = !!settings.debug_mode;
            const activeFcIndex = Number(data._active_fc_index || 1);
            const colorPreview = data._color_preview_override || {{}};
            const overlayStateDefaults = {{
                background: true,
                protboxes: true,
                multiProteins: false,
                ptms: true,
                ptmLabels: true,
                ptmSymbols: true,
                arrows: true,
                compounds: true,
                compoundLabels: true,
                groups: true,
                tooltips: true
            }};
            window.__mkViewerOverlayState = window.__mkViewerOverlayState || {{}};
            const overlayState = Object.assign({{}}, overlayStateDefaults, window.__mkViewerOverlayState[exportKey] || {{}});
            let tooltipsEnabled = overlayState.tooltips !== false;
            const searchSource = Object.keys(proteinCatalog).length ? proteinCatalog : (proteinData || {{}});
            const proteinSearchIndex = Object.entries(searchSource).map(([uniprot, protein]) => {{
                const geneSymbol = protein?.gene_symbol || protein?.label || protein?.backup_label || uniprot || 'Unknown';
                return {{
                    uniprot,
                    geneSymbol,
                    searchText: `${{uniprot}}|${{geneSymbol}}`
                }};
            }});
            const metaboliteSearchIndex = Object.entries(metaboliteCatalog).map(([hmdbId, metabolite]) => {{
                const resolvedHmdbId = String(metabolite?.hmdb_id || hmdbId || '').trim();
                const wikiId = String(metabolite?.wikipedia_id || metabolite?.display_label || '').trim();
                const keggId = String(metabolite?.kegg_id || '').trim();
                const displayLabel = String(metabolite?.display_label || wikiId || metabolite?.name || resolvedHmdbId || 'Unknown').trim();
                const searchBits = [
                    resolvedHmdbId,
                    wikiId,
                    keggId,
                    displayLabel,
                    String(metabolite?.name || '').trim(),
                    String(metabolite?.synonyms || '').trim()
                ].filter(Boolean);
                return {{
                    hmdbId: resolvedHmdbId,
                    wikipediaId: wikiId,
                    keggId,
                    displayLabel,
                    searchText: searchBits.join('|')
                }};
            }});
            const getViewportCenter = () => {{
                const width = Number(viewBox?.width) || {max_x};
                const height = Number(viewBox?.height) || {max_y};
                const originX = Number(viewBox?.x) || 0;
                const originY = Number(viewBox?.y) || 0;
                return {{
                    x: originX + width / 2,
                    y: originY + height / 2
                }};
            }};
            // Search the session's whole catalog on the server (the page holds only this
            // pathway's proteins). Each result carries enough of its record for the colour.
            const searchSessionProteins = async (query, limit) => {{
                const payload = await fetchCatalogJson({{ op: 'search', q: query, limit: Math.max(1, Number(limit) || 40) }});
                if (payload && payload.error) return {{ results: [], error: payload.error }};
                const results = ((payload && payload.results) || []).map(entry => ({{
                    uniprot: entry.uniprot,
                    geneSymbol: entry.geneSymbol,
                    color: entityColor(entry.record || {{}})
                }}));
                return {{ results, error: null }};
            }};
            const searchMetaboliteIndex = (regex, maxResults) => {{
                const matches = [];
                for (const entry of metaboliteSearchIndex) {{
                    if (matches.length >= maxResults) break;
                    if (!regex.test(entry.searchText)) continue;
                    const metabolite = metaboliteCatalog[entry.hmdbId] || {{}};
                    const wikiId = entry.wikipediaId || entry.displayLabel || '';
                    const idBits = [entry.hmdbId, wikiId].filter(Boolean);
                    matches.push({{
                        kind: 'metabolite',
                        key: entry.hmdbId,
                        hmdbId: entry.hmdbId,
                        wikipediaId: wikiId,
                        keggId: entry.keggId,
                        displayLabel: entry.displayLabel,
                        label: idBits.length ? `${{idBits.join(' - ')}}` : entry.displayLabel,
                        color: entityColor(metabolite)
                    }});
                }}
                return matches;
            }};
            const searchProteinCatalog = (query, limit = 40) => {{
                const trimmed = String(query || '').trim();
                if (!trimmed) {{
                    return {{ results: [], error: null }};
                }}
                if (catalogEndpoint) {{
                    return searchSessionProteins(trimmed, limit).catch(() => ({{ results: [], error: 'Search failed. Please try again.' }}));
                }}
                let regex = null;
                try {{
                    regex = new RegExp(trimmed, 'i');
                }} catch (err) {{
                    return {{ results: [], error: 'Invalid regex pattern.' }};
                }}
                const matches = [];
                const maxResults = Math.max(1, Number(limit) || 40);
                for (const entry of proteinSearchIndex) {{
                    if (regex.test(entry.searchText)) {{
                        const protein = searchSource[entry.uniprot] || {{}};
                        matches.push({{
                            uniprot: entry.uniprot,
                            geneSymbol: entry.geneSymbol,
                            color: entityColor(protein)
                        }});
                    }}
                    if (matches.length >= maxResults) break;
                }}
                return {{ results: matches, error: null }};
            }};
            const searchObjectCatalog = (query, limit = 40) => {{
                const trimmed = String(query || '').trim();
                if (!trimmed) {{
                    return {{ results: [], error: null }};
                }}
                let regex = null;
                try {{
                    regex = new RegExp(trimmed, 'i');
                }} catch (err) {{
                    return {{ results: [], error: 'Invalid regex pattern.' }};
                }}
                const matches = [];
                const maxResults = Math.max(1, Number(limit) || 40);
                if (catalogEndpoint) {{
                    return searchSessionProteins(trimmed, maxResults).then(proteins => {{
                        if (proteins.error) return proteins;
                        const results = proteins.results.map(entry => ({{
                            kind: 'protein',
                            key: entry.uniprot,
                            uniprot: entry.uniprot,
                            geneSymbol: entry.geneSymbol,
                            label: `${{entry.uniprot}} - ${{entry.geneSymbol}}`,
                            color: entry.color
                        }}));
                        results.push(...searchMetaboliteIndex(regex, maxResults - results.length));
                        return {{ results, error: null }};
                    }}).catch(() => ({{ results: [], error: 'Search failed. Please try again.' }}));
                }}
                for (const entry of proteinSearchIndex) {{
                    if (!regex.test(entry.searchText)) continue;
                    const protein = searchSource[entry.uniprot] || {{}};
                    matches.push({{
                        kind: 'protein',
                        key: entry.uniprot,
                        uniprot: entry.uniprot,
                        geneSymbol: entry.geneSymbol,
                        label: `${{entry.uniprot}} - ${{entry.geneSymbol}}`,
                        color: entityColor(protein)
                    }});
                    if (matches.length >= maxResults) {{
                        return {{ results: matches, error: null }};
                    }}
                }}
                matches.push(...searchMetaboliteIndex(regex, maxResults - matches.length));
                return {{ results: matches, error: null }};
            }};
            let protboxCounter = protBoxes.reduce((max, pb) => {{
                const val = Number(pb?.protbox_id);
                if (Number.isFinite(val)) {{
                    return Math.max(max, val);
                }}
                return max;
            }}, 0);
            let compoundAutoCounter = 0;
            let textAutoCounter = 0;
            let figureKeyCounter = 0;
            const registerCompoundAutoId = (value) => {{
                const match = /^compound_auto_(\\d+)$/.exec(value || '');
                if (match) {{
                    const num = Number(match[1]);
                    if (Number.isFinite(num)) {{
                        compoundAutoCounter = Math.max(compoundAutoCounter, num);
                    }}
                }}
            }};
            const registerTextAutoId = (value) => {{
                const match = /^text_auto_(\\d+)$/.exec(value || '');
                if (match) {{
                    const num = Number(match[1]);
                    if (Number.isFinite(num)) {{
                        textAutoCounter = Math.max(textAutoCounter, num);
                    }}
                }}
            }};
            const protboxDefaults = {{
                width: settings?.prot_box_width || 46,
                height: settings?.prot_box_height || 17
            }};
            // A function declaration, so code earlier in this scope (buildExportSnapshot on load) can call it.
            function normalizeProtboxId(value) {{ return value === undefined || value === null ? null : String(value); }}
            const findProtboxById = (protboxId) => {{
                const targetId = normalizeProtboxId(protboxId);
                if (targetId === null) return null;
                return protBoxes.find(pb => normalizeProtboxId(pb?.protbox_id) === targetId) || null;
            }};
            const ensureProtboxOverride = (protboxId, uniprot) => {{
                const pb = findProtboxById(protboxId);
                if (!pb || !uniprot) return null;
                if (!pb.ptm_overrides || typeof pb.ptm_overrides !== 'object') {{
                    pb.ptm_overrides = {{}};
                }}
                if (!pb.ptm_overrides[uniprot] || typeof pb.ptm_overrides[uniprot] !== 'object') {{
                    pb.ptm_overrides[uniprot] = {{}};
                }}
                return pb.ptm_overrides[uniprot];
            }};
            const getPtmOverride = (protboxOrId, uniprot, ptmKey) => {{
                if (!uniprot || !ptmKey) return null;
                const pb = typeof protboxOrId === 'object' && protboxOrId !== null ? protboxOrId : findProtboxById(protboxOrId);
                if (!pb) return null;
                const map = pb.ptm_overrides && pb.ptm_overrides[uniprot];
                return map && typeof map === 'object' ? map[ptmKey] || null : null;
            }};
            const recordPtmOverride = (protboxId, uniprot, ptmKey, payload = {{}}) => {{
                const overrides = ensureProtboxOverride(protboxId, uniprot);
                if (!overrides || !ptmKey || !payload || typeof payload !== 'object') return;
                overrides[ptmKey] = {{ ...(overrides[ptmKey] || {{}}), ...payload }};
                if (Object.prototype.hasOwnProperty.call(payload,'hidden')) overrides[ptmKey].layout_omitted = false;
            }};
            const getProtboxesForUniprot = (uniprot) => {{
                if (!uniprot) return [];
                return protBoxes.filter(pb => Array.isArray(pb?.proteins) && pb.proteins.includes(uniprot));
            }};
            const isPrimaryProtbox = (protboxId, uniprot) => {{
                if (!uniprot) return true;
                const matches = getProtboxesForUniprot(uniprot);
                if (!matches.length) return true;
                const firstId = normalizeProtboxId(matches[0]?.protbox_id);
                return firstId === normalizeProtboxId(protboxId);
            }};
            const arrowIdPattern = /^arrow_(\\d+)$/;
            const parseArrowIndex = (arrowId) => {{
                if (typeof arrowId !== 'string') return null;
                const match = arrowIdPattern.exec(arrowId);
                if (!match) return null;
                const idx = Number(match[1]);
                return Number.isFinite(idx) ? idx : null;
            }};
            const getArrowById = (arrowId) => {{
                const idx = parseArrowIndex(arrowId);
                if (idx === null) return null;
                return arrows[idx] || null;
            }};
            const arrowIdFromIndex = (index) => (Number.isInteger(index) && index >= 0 ? `arrow_${{index}}` : null);
            const getSelectedProtboxes = () => {{
                const ids = new Set();
                selectionMap.forEach(entry => {{
                    if (!entry) return;
                    if (entry.type === 'prot-box') {{
                        ids.add(entry.id);
                    }} else if (entry.type === 'group' && typeof collectProtboxesForGroup === 'function') {{
                        collectProtboxesForGroup(entry.id).forEach(pid => ids.add(pid));
                    }}
                }});
                return Array.from(ids);
            }};
            const clearArrowClipboardAttachments = (arrow) => {{
                if (!arrow || typeof arrow !== 'object') return arrow;
                [
                    'protbox_id', 'protbox_id_1', 'protbox_id_2',
                    'protbox_id_1_side', 'protbox_id_2_side',
                    'side', 'attached_arrow', 'attached_end',
                    'attached_arrow_1', 'attached_arrow_2',
                    'attached_end_1', 'attached_end_2'
                ].forEach((key) => {{
                    if (key in arrow) delete arrow[key];
                }});
                return arrow;
            }};
            const normalizeClipboardArrowSnapshot = (snapshot) => {{
                const clone = cloneData(snapshot);
                if (!clone || typeof clone !== 'object') return null;
                clearArrowClipboardAttachments(clone);
                if (!Array.isArray(clone.control_points) || !clone.control_points.length) {{
                    clone.control_points = [];
                }} else {{
                    clone.control_points = clone.control_points
                        .map((point) => {{
                            if (!point) return null;
                            return {{
                                x: Number(point.x || 0),
                                y: Number(point.y || 0),
                            }};
                        }})
                        .filter(Boolean);
                }}
                return clone;
            }};
            const getSelectedArrowIdsForClipboard = () => {{
                const ids = new Set();
                selectionMap.forEach((entry) => {{
                    if (!entry) return;
                    if (entry.type === 'arrow' || entry.type === 'arrow-hitbox') {{
                        if (entry.id) ids.add(String(entry.id));
                        return;
                    }}
                    if (entry.type === 'arrow-start' || entry.type === 'arrow-end' || entry.type === 'arrow-mid') {{
                        if (entry.id) ids.add(String(entry.id).replace(/_(start|end|mid)$/, ''));
                    }}
                }});
                const activeArrowId = resolveSelectedArrowActionId();
                if (activeArrowId) ids.add(String(activeArrowId));
                return Array.from(ids).filter((arrowId) => !!getArrowById(arrowId));
            }};
            const copySelectedArrowsToClipboard = () => {{
                const snapshots = getSelectedArrowIdsForClipboard()
                    .map((arrowId) => normalizeClipboardArrowSnapshot(getArrowById(arrowId)))
                    .filter(Boolean);
                if (!snapshots.length) return 0;
                arrowClipboard = snapshots;
                arrowClipboardPasteCount = 0;
                return snapshots.length;
            }};
            const buildArrowInputPayload = (arrow) => {{
                if (!arrow) return null;
                const payload = {{
                    line: arrow.line || 'arrow',
                    x1: Number(arrow.x1 || 0),
                    y1: Number(arrow.y1 || 0),
                    x2: Number(arrow.x2 || 0),
                    y2: Number(arrow.y2 || 0)
                }};
                if ('dashed' in arrow) payload.dashed = !!arrow.dashed;
                if (arrow.color) payload.color = arrow.color;
                if (arrow.keyword) payload.keyword = String(arrow.keyword);
                if (Array.isArray(arrow.control_points) && arrow.control_points.length) {{
                    payload.control_points = arrow.control_points.map((point) => {{
                        return {{
                            x: Number(point?.x || 0),
                            y: Number(point?.y || 0),
                        }};
                    }});
                }}
                return payload;
            }};
            const setArrowDashState = (arrowId, dashedOn) => {{
                const arrow = getArrowById(arrowId);
                if (!arrow) return;
                if (arrow.line === 'dashed_arrow') {{
                    arrow.line = 'arrow';
                }}
                arrow.dashed = !!dashedOn;
                updateArrowVisual(arrowId);
                translateArrowByDelta(arrowId, 0, 0);
                updateAttachedArrows(arrowId, 'start');
                updateAttachedArrows(arrowId, 'end');
            }};
            const getArrowBaseType = (arrow) => {{
                const rawType = String(arrow?.line || 'arrow');
                return rawType.startsWith('dashed_') ? rawType.replace(/^dashed_/, '') : rawType;
            }};
            const isArrowBent = (arrow) => {{
                const ctrlPoints = Array.isArray(arrow?.control_points) ? arrow.control_points : [];
                return ctrlPoints.length > 0;
            }};
            const getArrowMidpoint = (arrow) => {{
                const x1 = Number(arrow?.x1 || 0);
                const y1 = Number(arrow?.y1 || 0);
                const x2 = Number(arrow?.x2 || 0);
                const y2 = Number(arrow?.y2 || 0);
                if (!isArrowBent(arrow)) {{
                    return {{ x: (x1 + x2) * 0.5, y: (y1 + y2) * 0.5 }};
                }}
                const cp = Array.isArray(arrow?.control_points) ? arrow.control_points[0] : null;
                const cx = Number(cp?.x || ((x1 + x2) * 0.5));
                const cy = Number(cp?.y || ((y1 + y2) * 0.5));
                return {{
                    x: (0.25 * x1) + (0.5 * cx) + (0.25 * x2),
                    y: (0.25 * y1) + (0.5 * cy) + (0.25 * y2),
                }};
            }};
            const solveArrowControlFromMidpoint = (arrow, midpoint) => {{
                const x1 = Number(arrow?.x1 || 0);
                const y1 = Number(arrow?.y1 || 0);
                const x2 = Number(arrow?.x2 || 0);
                const y2 = Number(arrow?.y2 || 0);
                const midX = Number(midpoint?.x || ((x1 + x2) * 0.5));
                const midY = Number(midpoint?.y || ((y1 + y2) * 0.5));
                return {{
                    x: (2 * midX) - (0.5 * (x1 + x2)),
                    y: (2 * midY) - (0.5 * (y1 + y2)),
                }};
            }};
            const ensureArrowControlState = (arrow) => {{
                if (!arrow) return null;
                if (!Array.isArray(arrow.control_points)) {{
                    arrow.control_points = [];
                }}
                if (arrow.control_points.length) {{
                    const cp = arrow.control_points[0];
                    return {{
                        x: Number(cp?.x || 0),
                        y: Number(cp?.y || 0),
                    }};
                }}
                return null;
            }};
            const setArrowBentState = (arrow, bent, midpoint = null) => {{
                if (!arrow) return;
                if (!bent) {{
                    arrow.control_points = [];
                    return;
                }}
                const targetMidpoint = midpoint || getArrowMidpoint(arrow);
                arrow.control_points = [solveArrowControlFromMidpoint(arrow, targetMidpoint)];
            }};
            const buildArrowPathString = (arrow) => {{
                const x1 = Number(arrow?.x1 || 0);
                const y1 = Number(arrow?.y1 || 0);
                const x2 = Number(arrow?.x2 || 0);
                const y2 = Number(arrow?.y2 || 0);
                if (!isArrowBent(arrow)) {{
                    return `M ${{x1}} ${{y1}} L ${{x2}} ${{y2}}`;
                }}
                const cp = ensureArrowControlState(arrow);
                return `M ${{x1}} ${{y1}} Q ${{Number(cp?.x || 0)}} ${{Number(cp?.y || 0)}} ${{x2}} ${{y2}}`;
            }};
            const getArrowTangentAngle = (arrow, atStart = false) => {{
                const x1 = Number(arrow?.x1 || 0);
                const y1 = Number(arrow?.y1 || 0);
                const x2 = Number(arrow?.x2 || 0);
                const y2 = Number(arrow?.y2 || 0);
                if (!isArrowBent(arrow)) {{
                    return Math.atan2(y2 - y1, x2 - x1);
                }}
                const cp = ensureArrowControlState(arrow);
                if (atStart) {{
                    return Math.atan2(Number(cp?.y || 0) - y1, Number(cp?.x || 0) - x1);
                }}
                return Math.atan2(y2 - Number(cp?.y || 0), x2 - Number(cp?.x || 0));
            }};
            // 'circle' interactions end in an open circle that touches the target at the tip.
            const ARROW_CIRCLE_RADIUS = 3.5;
            const getArrowCircleCenter = (tipX, tipY, angle, radius = ARROW_CIRCLE_RADIUS) => ({{
                x: tipX - radius * Math.cos(angle),
                y: tipY - radius * Math.sin(angle),
            }});
            // Heads drawn from the WikiPathways MIM markers. Offsets are along the line (a, + towards the tip)
            // and across it (b), relative to the tip.
            const SHAPED_ARROW_HEAD_TYPES = new Set(['circle', 'binding', 'cleavage']);
            const getShapedArrowHeadPoints = (type, tipX, tipY, angle) => {{
                const dx = Math.cos(angle), dy = Math.sin(angle);
                const at = (a, b) => [tipX + a * dx - b * dy, tipY + a * dy + b * dx];
                if (type === 'binding') return [at(0, 0), at(-6.5, 3.25), at(-6.5 * 7 / 12, 0), at(-6.5, -3.25)]; // notched arrowhead
                if (type === 'cleavage') return [at(-4, 0), at(-4, -7.5), at(5, 7.5)]; // tick, then a slash across the line
                return [];
            }};
            const drawShapedArrowHead = (arrowId, type, tipX, tipY, angle, color) => {{
                const attrs = {{ 'data-id': `${{arrowId}}_head`, 'data-type': 'arrow-head', 'data-head-shape': type }};
                if (type === 'circle') {{
                    const center = getArrowCircleCenter(tipX, tipY, angle);
                    return arrowGroup.circle(ARROW_CIRCLE_RADIUS * 2).center(center.x, center.y).fill('#ffffff').stroke({{ color, width: 1 }}).attr(attrs);
                }}
                const points = getShapedArrowHeadPoints(type, tipX, tipY, angle);
                if (type === 'cleavage') return arrowGroup.polyline(points).fill('none').stroke({{ color, width: 1 }}).attr(attrs);
                return arrowGroup.polygon(points).fill(color).stroke({{ color, width: 0 }}).attr(attrs);
            }};
            const updateShapedArrowHead = (head, type, tipX, tipY, angle) => {{
                if (!head) return;
                if (type === 'circle') {{
                    const center = getArrowCircleCenter(tipX, tipY, angle);
                    if (typeof head.center === 'function') head.center(center.x, center.y);
                }} else if (typeof head.plot === 'function') {{
                    head.plot(getShapedArrowHeadPoints(type, tipX, tipY, angle));
                }}
            }};
            const getArrowDecorPoints = (tipX, tipY, angle, size) => {{
                return {{
                    left: {{
                        x: tipX - size * Math.cos(angle + Math.PI / 6),
                        y: tipY - size * Math.sin(angle + Math.PI / 6),
                    }},
                    right: {{
                        x: tipX - size * Math.cos(angle - Math.PI / 6),
                        y: tipY - size * Math.sin(angle - Math.PI / 6),
                    }},
                    tip: {{ x: tipX, y: tipY }},
                }};
            }};
            const getArrowInhibitorBarAngle = (arrow, fallbackAngle) => {{
                const side = String(arrow?.protbox_id_2_side || '').trim().toLowerCase();
                if (arrow?.protbox_id_2 && side) {{
                    if (side === 'north' || side === 'south') return 0;
                    if (side === 'east' || side === 'west') return Math.PI / 2;
                }}
                return fallbackAngle + (Math.PI / 2);
            }};
            const getArrowInhibitorBar = (tipX, tipY, barAngle, size) => {{
                return {{
                    left: {{
                        x: tipX + Math.cos(barAngle) * size,
                        y: tipY + Math.sin(barAngle) * size,
                    }},
                    right: {{
                        x: tipX - Math.cos(barAngle) * size,
                        y: tipY - Math.sin(barAngle) * size,
                    }},
                }};
            }};
            let applyArrowAppearanceTrim = null;
            const refreshArrowGeometry = (arrowId) => {{
                const arrow = getArrowById(arrowId);
                if (!arrow) return;
                const line = draw.findOne(`[data-id="${{arrowId}}"]`);
                const hit = draw.findOne(`[data-id="${{arrowId}}_hit"]`);
                const head = draw.findOne(`[data-id="${{arrowId}}_head"]`);
                const group = arrowHandleGroups[arrowId] || {{}};
                if (!line || !hit) return;
                const pathStr = buildArrowPathString(arrow);
                const x1 = Number(arrow.x1 || 0);
                const y1 = Number(arrow.y1 || 0);
                const x2 = Number(arrow.x2 || 0);
                const y2 = Number(arrow.y2 || 0);
                line.plot(pathStr);
                hit.plot(pathStr);
                line.attr({{ x1, y1, x2, y2 }});
                hit.attr({{ x1, y1, x2, y2 }});
                if (isArrowBent(arrow)) {{
                    const cp = ensureArrowControlState(arrow);
                    line.attr({{ cx: Number(cp?.x || 0), cy: Number(cp?.y || 0) }});
                    hit.attr({{ cx: Number(cp?.x || 0), cy: Number(cp?.y || 0) }});
                }} else {{
                    line.attr({{ cx: null, cy: null }});
                    hit.attr({{ cx: null, cy: null }});
                }}
                if (group.startHandle) group.startHandle.cx(x1).cy(y1);
                if (group.endHandle) group.endHandle.cx(x2).cy(y2);
                if (group.headHitbox) group.headHitbox.cx(x2).cy(y2);
                if (group.midHandle) {{
                    const midpoint = getArrowMidpoint(arrow);
                    group.midHandle.cx(Number(midpoint.x || 0)).cy(Number(midpoint.y || 0));
                    group.midHandle.fill(isArrowBent(arrow) ? '#2563eb' : '#94a3b8');
                }}
                const arrowSize = 5;
                const baseType = getArrowBaseType(arrow);
                if (head) {{
                    if (baseType === 'arrow') {{
                        const angle = getArrowTangentAngle(arrow, false);
                        const decor = getArrowDecorPoints(x2, y2, angle, arrowSize);
                        head.plot([[decor.tip.x, decor.tip.y], [decor.left.x, decor.left.y], [decor.right.x, decor.right.y]]);
                    }} else if (baseType === 'inhibition') {{
                        const angle = getArrowTangentAngle(arrow, false);
                        const barAngle = getArrowInhibitorBarAngle(arrow, angle);
                        const bar = getArrowInhibitorBar(x2, y2, barAngle, arrowSize);
                        head.plot(bar.left.x, bar.left.y, bar.right.x, bar.right.y);
                    }} else if (SHAPED_ARROW_HEAD_TYPES.has(baseType)) {{
                        updateShapedArrowHead(head, baseType, x2, y2, getArrowTangentAngle(arrow, false));
                    }}
                }}
                bringArrowControlsToFront(arrowId);
                if (typeof applyArrowAppearanceTrim === 'function') {{
                    try {{ applyArrowAppearanceTrim(arrowId); }} catch (trimErr) {{ console.warn('m3: unable to apply edge trim', trimErr); }}
                }}
            }};
            const bringArrowControlsToFront = (arrowId) => {{
                if (!arrowId) return;
                const line = draw.findOne(`[data-id="${{arrowId}}"]`);
                const hit = draw.findOne(`[data-id="${{arrowId}}_hit"]`);
                const head = draw.findOne(`[data-id="${{arrowId}}_head"]`);
                const group = arrowHandleGroups[arrowId] || {{}};
                try {{ if (handleGroup?.front) handleGroup.front(); }} catch (err) {{}}
                try {{ if (line?.front) line.front(); }} catch (err) {{}}
                try {{ if (head?.front) head.front(); }} catch (err) {{}}
                try {{ if (hit?.front) hit.front(); }} catch (err) {{}}
                try {{ if (group.headHitbox?.front) group.headHitbox.front(); }} catch (err) {{}}
                try {{ if (group.startHandle?.front) group.startHandle.front(); }} catch (err) {{}}
                try {{ if (group.endHandle?.front) group.endHandle.front(); }} catch (err) {{}}
                try {{ if (group.midHandle?.front) group.midHandle.front(); }} catch (err) {{}}
            }};
            const findArrowBetweenProtboxes = (idA, idB) => {{
                const a = normalizeProtboxId(idA);
                const b = normalizeProtboxId(idB);
                if (!a || !b) return null;
                for (let i = 0; i < arrows.length; i++) {{
                    const ar = arrows[i];
                    if (!ar) continue;
                    const p1 = normalizeProtboxId(ar.protbox_id_1);
                    const p2 = normalizeProtboxId(ar.protbox_id_2);
                    if ((p1 === a && p2 === b) || (p1 === b && p2 === a)) {{
                        return arrowIdFromIndex(i);
                    }}
                }}
                return null;
            }};
            const ensureNumber = (value, fallback) => {{
                const num = Number(value);
                return Number.isFinite(num) ? num : fallback;
            }};
            const toFiniteNumber = (value) => {{
                if (value === null || value === undefined) return null;
                const num = Number(value);
                return Number.isFinite(num) ? num : null;
            }};
            const resolveCoordinate = (overrideVal, baseVal) => {{
                const overrideNum = toFiniteNumber(overrideVal);
                if (overrideNum !== null) return overrideNum;
                return toFiniteNumber(baseVal);
            }};
            const resolvePtmShapeCoordinate = (override, ptm, field) => toFiniteNumber(
                override && Object.prototype.hasOwnProperty.call(override, field) ? override[field] : ptm[field]
            );
            const parsePtmElementId = (elementId) => {{
                if (!elementId) return null;
                const str = String(elementId);
                let proto = null;
                let core = str;
                if (str.includes('__')) {{
                    const parts = str.split('__');
                    proto = parts.shift() || null;
                    core = parts.join('__');
                }}
                const parts = core.split('_');
                if (parts.length < 3) return null;
                const suffix = parts.pop();
                const uniprot = parts.shift();
                const ptmKey = parts.join('_');
                if (!uniprot || !ptmKey) return null;
                return {{ uniprot, ptmKey, suffix, protboxId: proto }};
            }};
            const ptmElementId = (protboxId, uniprot, ptmKey, suffix) => {{
                const pid = normalizeProtboxId(protboxId) || 'pb';
                return `${{pid}}__${{uniprot}}_${{ptmKey}}_${{suffix}}`;
            }};
            const pickSettingValue = (key, fallback = null) => {{
                if (colorPreview[key] !== undefined && colorPreview[key] !== null) {{
                    return colorPreview[key];
                }}
                if (settings && settings[key] !== undefined && settings[key] !== null) {{
                    return settings[key];
                }}
                return fallback;
            }};
            const defaultGray = 'rgb(128,128,128)';
            const clampChannel = (value) => Math.min(255, Math.max(0, Math.round(value)));
            const toRgbString = (arr, fallback = defaultGray) => {{
                if (!Array.isArray(arr) || arr.length !== 3) return fallback;
                const parsed = arr.map((v) => Number(v));
                if (parsed.some((v) => !Number.isFinite(v))) return fallback;
                const clamped = parsed.map(clampChannel);
                return `rgb(${{clamped.join(',')}})`;
            }};
            const parseFoldChange = (entity, idx = activeFcIndex) => {{
                if (!entity) return null;
                const key = `fold_change_${{idx}}`;
                const raw = entity[key];
                if (raw === null || raw === undefined) return null;
                const num = Number(raw);
                return Number.isFinite(num) ? num : null;
            }};
            const parseOutlineFoldChange = (entity, idx = activeFcIndex) => {{
                if (!entity) return null;
                const key = `outline_fold_change_${{idx}}`;
                const raw = entity[key];
                if (raw === null || raw === undefined || (typeof raw === 'string' && !raw.trim())) return null;
                const num = Number(raw);
                return Number.isFinite(num) ? num : null;
            }};
            const gradientConfig = (() => {{
                const normalizeColor = (arr, fallback) => {{
                    if (!Array.isArray(arr) || arr.length !== 3) return fallback;
                    const parsed = arr.map((v) => Number(v));
                    return parsed.some((v) => !Number.isFinite(v)) ? fallback : parsed;
                }};
                const toNumberOr = (value, fallback) => {{
                    const num = Number(value);
                    return Number.isFinite(num) ? num : fallback;
                }};
                const normalizeStops = (rawStops) => {{
                    if (!Array.isArray(rawStops)) return [];
                    const rows = [];
                    rawStops.forEach((entry) => {{
                        if (!entry || typeof entry !== 'object') return;
                        const value = Number(entry.value);
                        const color = normalizeColor(entry.color || entry.rgb, null);
                        if (!Number.isFinite(value) || !color) return;
                        rows.push({{ value, color }});
                    }});
                    if (!rows.length) return [];
                    const dedup = new Map();
                    rows.forEach((row) => dedup.set(Number(row.value), row.color));
                    return Array.from(dedup.entries())
                        .map(([value, color]) => ({{ value: Number(value), color }}))
                        .sort((a, b) => a.value - b.value);
                }};
                const negLimit = toNumberOr(pickSettingValue('max_negative', -2), -2) || -2;
                const posLimit = toNumberOr(pickSettingValue('max_positive', 2), 2) || 2;
                const negColor = normalizeColor(pickSettingValue('negative_color', [2, 81, 150]), [2, 81, 150]);
                const posColor = normalizeColor(pickSettingValue('positive_color', [253, 179, 56]), [253, 179, 56]);
                const rawStops = normalizeStops(pickSettingValue('gradient_stops', []));
                const stops = rawStops.length >= 2
                    ? rawStops
                    : [
                        {{ value: negLimit === 0 ? -2 : negLimit, color: negColor }},
                        {{ value: 0, color: [255, 255, 255] }},
                        {{ value: posLimit === 0 ? 2 : posLimit, color: posColor }},
                    ].sort((a, b) => a.value - b.value);
                const customOutlineStops = normalizeStops(pickSettingValue('outline_gradient_stops', []));
                const outlineStops = !pickSettingValue('outline_use_node_gradient', true) && customOutlineStops.length >= 2
                    ? customOutlineStops : stops;
                return {{
                    negColor,
                    posColor,
                    maxNeg: Number(stops[0].value),
                    maxPos: Number(stops[stops.length - 1].value),
                    stops,
                    outlineStops,
                }};
            }})();
            const protOutlineWidth = (() => {{
                const raw = Number(pickSettingValue('prot_outline_width', 1));
                return Number.isFinite(raw) && raw >= 0 ? raw : 1;
            }})();
            const ptmOutlineWidth = (() => {{
                const raw = Number(pickSettingValue('ptm_outline_width', 1));
                return Number.isFinite(raw) && raw >= 0 ? raw : 1;
            }})();
            const gradientColorFromFold = (foldValue, useOutline = false) => {{
                if (!Number.isFinite(foldValue)) return defaultGray;
                const stops = useOutline ? gradientConfig.outlineStops : gradientConfig.stops;
                if (stops.length < 2) return defaultGray;
                if (foldValue <= Number(stops[0].value)) {{
                    return `rgb(${{stops[0].color.map(clampChannel).join(',')}})`;
                }}
                if (foldValue >= Number(stops[stops.length - 1].value)) {{
                    return `rgb(${{stops[stops.length - 1].color.map(clampChannel).join(',')}})`;
                }}
                for (let idx = 0; idx < stops.length - 1; idx += 1) {{
                    const left = stops[idx];
                    const right = stops[idx + 1];
                    const leftV = Number(left.value);
                    const rightV = Number(right.value);
                    if (foldValue < leftV || foldValue > rightV) continue;
                    const t = rightV === leftV ? 1 : ((foldValue - leftV) / (rightV - leftV));
                    const blended = [0, 1, 2].map((cIdx) => clampChannel(((1 - t) * Number(left.color[cIdx])) + (t * Number(right.color[cIdx]))));
                    return `rgb(${{blended.join(',')}})`;
                }}
                return `rgb(${{stops[stops.length - 1].color.map(clampChannel).join(',')}})`;
            }};
            const entityColor = (entity, idx = activeFcIndex) => {{
                if (pickSettingValue('input_layout', 'basic') === 'static_significance') {{
                    return toRgbString(entity && entity[`fc_color_${{idx}}`]);
                }}
                const foldVal = parseFoldChange(entity, idx);
                if (foldVal !== null) {{
                    return gradientColorFromFold(foldVal);
                }}
                return toRgbString(entity && entity[`fc_color_${{idx}}`]);
            }};
            const entityOutlineColor = (entity, idx = activeFcIndex) => {{
                if (['basic', 'outline_significance', 'static_significance'].includes(pickSettingValue('input_layout', 'basic'))) {{
                    return toRgbString(entity && entity[`outline_color_${{idx}}`], 'black');
                }}
                const foldVal = parseOutlineFoldChange(entity, idx);
                if (foldVal !== null) {{
                    return gradientColorFromFold(foldVal, true);
                }}
                if (Object.prototype.hasOwnProperty.call(entity || {{}}, `outline_fold_change_${{idx}}`)) return 'black';
                return toRgbString(entity && entity[`outline_color_${{idx}}`], 'black');
            }};
            const proteinOutlineColor = (entity, idx = activeFcIndex) => {{
                if (pickSettingValue('use_black_protein_outlines', false) && pickSettingValue('input_layout', 'basic') !== 'outline_significance') {{
                    return 'black';
                }}
                return entityOutlineColor(entity, idx);
            }};
            const temporalModeEnabled = () => Boolean(pickSettingValue('temporal_mode', Boolean(viewerSettings.temporal_mode)));
            {LABEL_RULE_COLOR_JS}
            // Label color from the Settings tab's thresholds, or null to keep the usual color
            // (docs/label_color_thresholds_plan.md). kind: 'protein' or 'metabolite'.
            // Thresholds apply only while the node is drawn in one color. In Multi-Comparison Mode a node type
            // whose dataset has several comparisons is split into slices; one with a single comparison is not.
            const labelRuleSplit = (entity, kind) => temporalModeEnabled() && (kind === 'protein'
                ? getProtboxTemporalSegmentCount(entity) > 1
                : measuredTemporalIndices(entity, 'compound').length > 1);
            const labelRuleColor = (entity, kind, idx = activeFcIndex) => {{
                if (!entity || entity.ptm_only_protein) return null;
                const split = labelRuleSplit(entity, kind);
                return mkLabelRuleColor(pickSettingValue('label_color_rules', null), parseFoldChange(entity, idx), {{
                    kind,
                    multiComparison: split,
                    staticSignificance: pickSettingValue('input_layout', 'basic') === 'static_significance',
                    significant: entity[`significance_state_${{idx}}`] === 'significant',
                }});
            }};
            const numericTemporalIndices = (entity) => {{
                const indices = Object.keys(entity || {{}}).map(key => {{
                    const match = key.match(/^fold_change_(\d+)$/);
                    return match ? Number(match[1]) : null;
                }}).filter(idx => idx && Number.isFinite(Number(entity[`fold_change_${{idx}}`])) && entity[`fold_change_${{idx}}`] !== null && entity[`fold_change_${{idx}}`] !== '');
                return indices.sort((a, b) => a - b);
            }};
            const ptmDatasetComparisonIndices = new Map();
            Object.values(proteinData || {{}}).forEach(protein => {{
                Object.values(protein?.PTMs || {{}}).forEach(ptm => {{
                    const datasetId = String(ptm?.dataset_id || '');
                    if (!datasetId) return;
                    const indices = ptmDatasetComparisonIndices.get(datasetId) || new Set();
                    numericTemporalIndices(ptm).forEach(idx => indices.add(idx));
                    ptmDatasetComparisonIndices.set(datasetId, indices);
                }});
            }});
            const measuredTemporalIndices = (entity, kind = 'ptm') => {{
                const assignedIndices = Array.isArray(entity?.measured_comparison_indices)
                    ? [...new Set(entity.measured_comparison_indices.map(Number).filter(idx => Number.isInteger(idx) && idx > 0 && idx <= comparisonNames.length))].sort((a, b) => a - b)
                    : [];
                if (assignedIndices.length) return assignedIndices;
                const datasetId = String(entity?.dataset_id || '');
                const datasetIndices = datasetId ? ptmDatasetComparisonIndices.get(datasetId) : null;
                if (datasetIndices?.size) return [...datasetIndices].sort((a, b) => a - b);
                const ownIndices = numericTemporalIndices(entity);
                if (kind === 'compound' && ownIndices.length) {{
                    const compoundIndices = new Set();
                    compounds.forEach(compound => numericTemporalIndices(compound).forEach(idx => compoundIndices.add(idx)));
                    if (compoundIndices.size) return [...compoundIndices].sort((a, b) => a - b);
                }}
                return ownIndices.length ? ownIndices : [1];
            }};
            const getProtboxTemporalSegmentCount = (protein) => {{
                const configuredColumns = pickSettingValue('main_columns', []);
                if (Array.isArray(configuredColumns) && configuredColumns.length) {{
                    return configuredColumns.length;
                }}
                if (!protein || typeof protein !== 'object') {{
                    return 1;
                }}
                let maxIndex = 0;
                Object.keys(protein).forEach((key) => {{
                    const match = key.match(/^(?:fold_change|fc_color)_(\d+)$/);
                    if (!match) return;
                    const idx = Number(match[1]);
                    if (Number.isFinite(idx) && idx > maxIndex) {{
                        maxIndex = idx;
                    }}
                }});
                return Math.max(1, maxIndex);
            }};
            const hasProtboxTemporalOutlineData = (protein, segmentCount) => {{
                if (!protein || typeof protein !== 'object') {{
                    return false;
                }}
                if (pickSettingValue('input_layout', 'basic') === 'outline_significance') {{
                    return true;
                }}
                for (let idx = 1; idx <= segmentCount; idx += 1) {{
                    if (parseOutlineFoldChange(protein, idx) !== null) {{
                        return true;
                    }}
                }}
                return false;
            }};
            const syncProtboxSegments = (protboxId, protein, rect, x, y, width, height) => {{
                if (!protboxId || !rect) return;
                const entries = elementGroups[protboxId] || (elementGroups[protboxId] = []);
                elementGroups[protboxId] = entries.filter((entry) => {{
                    const dtype = entry?.element?.attr ? entry.element.attr('data-type') : null;
                    if (dtype !== 'prot-box-segment' && dtype !== 'prot-box-outline') {{
                        return true;
                    }}
                    try {{
                        entry.element.remove();
                    }} catch (segmentErr) {{}}
                    return false;
                }});
                const shouldSegment = temporalModeEnabled();
                const segmentCount = shouldSegment ? getProtboxTemporalSegmentCount(protein) : 1;
                rect.attr('data-comparison-segments', segmentCount > 1 ? segmentCount : null);
                if (!shouldSegment || segmentCount <= 1) {{
                    rect.fill(entityColor(protein));
                    rect.stroke({{ color: proteinOutlineColor(protein), width: protOutlineWidth }});
                    return;
                }}
                rect.fill('none');
                const hasSegmentedOutline = hasProtboxTemporalOutlineData(protein, segmentCount);
                rect.stroke(hasSegmentedOutline ? {{ color: 'none', width: 0 }} : {{ color: proteinOutlineColor(protein), width: protOutlineWidth }});
                const baseSegmentWidth = width / segmentCount;
                let segmentX = x;
                const segmentBounds = [];
                for (let idx = 1; idx <= segmentCount; idx += 1) {{
                    const nextX = idx === segmentCount ? (x + width) : (x + (baseSegmentWidth * idx));
                    const segmentWidth = Math.max(0, nextX - segmentX);
                    segmentBounds.push({{ idx, x1: segmentX, x2: nextX, width: segmentWidth }});
                    const segment = protboxGroup
                        .rect(segmentWidth, height)
                        .move(segmentX, y)
                        .fill(entityColor(protein, idx))
                        .stroke({{ color: 'none', width: 0 }})
                        .attr({{
                            'data-id': `${{protboxId}}_segment_${{idx}}`,
                            'data-type': 'prot-box-segment',
                            'data-protbox-id': protboxId,
                            'data-comparison-name': comparisonNames[idx - 1] || '',
                            'pointer-events': 'none'
                        }});
                    try {{
                        if (rect.node?.parentNode && segment.node) {{
                            rect.node.parentNode.insertBefore(segment.node, rect.node);
                        }}
                    }} catch (segmentOrderErr) {{}}
                    elementGroups[protboxId].push({{
                        element: segment,
                        offsetX: segmentX - x,
                        offsetY: 0,
                        jsonX: segmentX,
                        jsonY: y
                    }});
                    segmentX = nextX;
                }}
                if (!hasSegmentedOutline || protOutlineWidth <= 0) {{
                    return;
                }}
                const makeOutline = (nodeId, x1, y1, x2, y2, color) => {{
                    const line = protboxGroup
                        .line(x1, y1, x2, y2)
                        .stroke({{ color, width: protOutlineWidth, linecap: 'butt', linejoin: 'miter' }})
                        .attr({{
                            'data-id': nodeId,
                            'data-type': 'prot-box-outline',
                            'data-protbox-id': protboxId,
                            'pointer-events': 'none'
                        }});
                    try {{
                        if (rect.node?.parentNode && line.node) {{
                            rect.node.parentNode.insertBefore(line.node, rect.node);
                        }}
                    }} catch (outlineOrderErr) {{}}
                    elementGroups[protboxId].push({{ element: line, offsetX: 0, offsetY: 0, jsonX: x1, jsonY: y1 }});
                }};
                segmentBounds.forEach((segment) => {{
                    const color = proteinOutlineColor(protein, segment.idx);
                    makeOutline(`${{protboxId}}_outline_top_${{segment.idx}}`, segment.x1, y, segment.x2, y, color);
                    makeOutline(`${{protboxId}}_outline_bottom_${{segment.idx}}`, segment.x1, y + height, segment.x2, y + height, color);
                }});
                const leftColor = proteinOutlineColor(protein, 1);
                const rightColor = proteinOutlineColor(protein, segmentCount);
                makeOutline(`${{protboxId}}_outline_left`, x, y, x, y + height, leftColor);
                makeOutline(`${{protboxId}}_outline_right`, x + width, y, x + width, y + height, rightColor);
            }};
            const getPtmTemporalSegmentCount = (ptm) => {{
                return measuredTemporalIndices(ptm).length;
            }};
            const hasPtmTemporalOutlineData = (ptm, segmentCount) => {{
                if (!ptm || typeof ptm !== 'object') {{
                    return false;
                }}
                for (const idx of measuredTemporalIndices(ptm)) {{
                    if (parseOutlineFoldChange(ptm, idx) !== null) {{
                        return true;
                    }}
                    const outlineColorKey = `outline_color_${{idx}}`;
                    if (Object.prototype.hasOwnProperty.call(ptm, outlineColorKey) && ptm[outlineColorKey] !== null && ptm[outlineColorKey] !== undefined) {{
                        return true;
                    }}
                }}
                return false;
            }};
            const getPtmShapeCenter = (shapeObj) => {{
                if (!shapeObj) return {{ x: 0, y: 0 }};
                if (shapeObj.type === 'circle') {{
                    return {{ x: toCoordinateNumber(shapeObj.cx && shapeObj.cx()), y: toCoordinateNumber(shapeObj.cy && shapeObj.cy()) }};
                }}
                if (shapeObj.type === 'polygon' && shapeObj.node.points.numberOfItems) {{
                    // A hidden SVG has no layout box. Its vertices still give the shape center.
                    const points = Array.from(shapeObj.node.points);
                    const xs = points.map(point => point.x);
                    const ys = points.map(point => point.y);
                    return {{ x: (Math.min(...xs) + Math.max(...xs)) / 2, y: (Math.min(...ys) + Math.max(...ys)) / 2 }};
                }}
                const width = toCoordinateNumber(shapeObj.width && shapeObj.width(), 0);
                const height = toCoordinateNumber(shapeObj.height && shapeObj.height(), 0);
                return {{
                    x: toCoordinateNumber(shapeObj.x && shapeObj.x(), 0) + (width / 2),
                    y: toCoordinateNumber(shapeObj.y && shapeObj.y(), 0) + (height / 2)
                }};
            }};
            const multiplePtmDatasets = (data?.general_data?.data?.ptm || []).length > 1 ||
                new Set(Object.values(proteinData).flatMap(protein => Object.values(protein.PTMs || {{}}).map(ptm => ptm.dataset_id).filter(Boolean))).size > 1;
            const getPtmRenderSpec = (ptm, centerX, centerY) => {{
                const radius = settings.ptm_circle_radius || 5;
                const nativeShape = (ptm?.shape || 'circle').toLowerCase();
                const segmentCount = temporalModeEnabled() ? getPtmTemporalSegmentCount(ptm) : 1;
                const wide = segmentCount >= 3 && !multiplePtmDatasets;
                const renderShape = mkPtmGeometry.renderShape(nativeShape, wide);
                const width = wide
                    ? Math.max(radius * 4, segmentCount * radius * 1.5)
                    : (radius * 2);
                const height = radius * 2;
                return {{
                    radius,
                    nativeShape,
                    renderShape,
                    segmentCount,
                    width,
                    height,
                    left: centerX - (width / 2),
                    top: centerY - radius,
                    centerX,
                    centerY
                }};
            }};
            // Multi-Comparison PTM tags: site label outside the PTM with its icon on the right
            // (Global Settings; docs/multi_comparison_ptm_labels_outside_plan.md).
            const ptmTagModeEnabled = () => temporalModeEnabled() && Boolean(pickSettingValue('mc_ptm_text_outside', false));
            const shouldUseInternalTemporalPtmText = (ptm) => {{
                if (!temporalModeEnabled() || ptmTagModeEnabled()) {{
                    return false;
                }}
                return !multiplePtmDatasets && getPtmTemporalSegmentCount(ptm) >= 3;
            }};
            // Obstacles for automatic tag placement: protein boxes, metabolites, text labels, and the
            // PTM shapes and tags placed so far. Built once per render; placed PTMs are appended.
            let ptmTagObstacles = null;
            const collectPtmTagObstacles = () => {{
                const list = [];
                const stretch = typeof boxYStretch === 'number' && Number.isFinite(boxYStretch) ? boxYStretch : 1;
                (Array.isArray(protBoxes) ? protBoxes : []).forEach((pb) => {{
                    const id = pb && pb.protbox_id;
                    if (!id) return;
                    const rectEl = draw.findOne(`[data-type="prot-box"][data-id="${{id}}"]`);
                    const rect = rectEl
                        ? {{ x: Number(rectEl.x()) || 0, y: Number(rectEl.y()) || 0, w: Number(rectEl.width()) || 0, h: Number(rectEl.height()) || 0 }}
                        : {{ x: Number(pb.x) || 0, y: Math.round((Number(pb.y) || 0) * stretch), w: Number(pb.width) || 46, h: Number(pb.height) || 17 }};
                    list.push({{ rect, kind: 'box', owner: String(id) }});
                }});
                (Array.isArray(compounds) ? compounds : []).forEach((compound) => {{
                    if (!compound) return;
                    const w = Number(compound.width) || 14;
                    const h = Number(compound.height) || 14;
                    list.push({{ rect: {{ x: (Number(compound.x) || 0) - w / 2, y: (Number(compound.y) || 0) - h / 2, w, h }}, kind: 'object' }});
                }});
                (Array.isArray(textBlocks) ? textBlocks : []).forEach((tb) => {{
                    if (!tb || tb.shape_type || !String(tb.text || tb.label || '').trim()) return;
                    const w = Number(tb.width) || 0;
                    const h = Number(tb.height) || 0;
                    if (w > 0 && h > 0) list.push({{ rect: {{ x: Number(tb.x) || 0, y: Number(tb.y) || 0, w, h }}, kind: 'object' }});
                }});
                draw.node.querySelectorAll('[data-type="ptm-shape"], [data-type="ptm-label"], [data-type="ptm-symbol"]').forEach((el) => {{
                    try {{
                        const b = el.getBBox();
                        list.push({{ rect: {{ x: b.x, y: b.y, w: b.width, h: b.height }}, kind: el.getAttribute('data-type') === 'ptm-shape' ? 'ptm' : 'tag' }});
                    }} catch (_) {{}}
                }});
                return list;
            }};
            // Chooses the slot and label side for an automatic PTM: the first candidate (preferred slot,
            // then the slot priority) whose tag covers at most 10% of other objects. null = keep the old rule.
            const pickPtmTagPlacement = (protboxId, ptm, preferredKey, claimedSnapKeys) => {{
                if (!ptmTagModeEnabled() || !ptm) return null;
                const snaps = protboxSnapPoints[protboxId];
                if (!snaps) return null;
                const appearance = (typeof activeAppearance === 'object' && activeAppearance) || {{}};
                const labelSize = Number(appearance.ptm_label_size || settings.ptm_label_size || 10);
                const iconSize = Number(appearance.ptm_symbol_size || ptm.symbol_size || settings.ptm_label_size || 10);
                const size = mkPtmTagLayout.tagSize({{
                    label: String(ptm.label || ''), labelSize, labelFont: appearance.ptm_label_font || settings.ptm_label_font || 'Arial',
                    iconSize, hasIcon: !!(ptm.symbol || ptm.symbol_icon),
                }});
                if (!(size.w > 0)) return null;
                const order = [];
                const pushKey = (key) => {{
                    const normalized = String(key || '').toUpperCase();
                    if (normalized && snaps[normalized] && !order.includes(normalized)) order.push(normalized);
                }};
                pushKey(preferredKey);
                (ptmPositionPriority || []).forEach(pushKey);
                Object.keys(snaps).forEach(pushKey);
                const candidates = order
                    .filter((key) => !(claimedSnapKeys && claimedSnapKeys.has(key)) && !isAutomaticPtmPositionBlocked(protboxId, key))
                    .map((key) => {{
                        const point = snaps[key];
                        const spec = getPtmRenderSpec(ptm, point.x, point.y);
                        return {{ key, x: point.x, y: point.y, shape: {{ x: spec.left, y: spec.top, w: spec.width, h: spec.height }} }};
                    }});
                if (!candidates.length) return null;
                if (!ptmTagObstacles) ptmTagObstacles = collectPtmTagObstacles();
                const pick = mkPtmTagLayout.choose({{ candidates, size, obstacles: ptmTagObstacles, ownerId: String(protboxId) }});
                if (!pick) return null;
                const chosen = candidates.find((candidate) => candidate.key === pick.key);
                ptmTagObstacles.push({{ rect: pick.shape, kind: 'ptm' }}, {{ rect: pick.tag, kind: 'tag' }});
                const centerY = pick.tag.y + pick.tag.h / 2;
                return {{
                    key: pick.key, x: chosen.x, y: chosen.y, crowded: !!pick.crowded,
                    labelX: pick.tag.x, labelY: centerY,
                    symbolX: pick.tag.x + size.labelWidth + size.gap + size.icon / 2, symbolY: centerY,
                }};
            }};
            // PTMs drawn without a tag choice (moved by the user) still block later tags.
            const notePtmTagObstacles = (protboxId, uniprot, ptmKey) => {{
                if (!ptmTagModeEnabled() || !ptmTagObstacles) return;
                ['shape', 'label', 'symbol'].forEach((suffix) => {{
                    const el = draw.node.querySelector(`[data-id="${{CSS.escape(ptmElementId(protboxId, uniprot, ptmKey, suffix))}}"]`);
                    if (!el) return;
                    try {{
                        const b = el.getBBox();
                        ptmTagObstacles.push({{ rect: {{ x: b.x, y: b.y, w: b.width, h: b.height }}, kind: suffix === 'shape' ? 'ptm' : 'tag' }});
                    }} catch (_) {{}}
                }});
            }};
            // Keeps each tag's icon just right of its label: after drawing, dragging, undo, layout
            // reloads and appearance changes (a MutationObserver watches the labels).
            const syncPtmTagIcon = (labelEl) => {{
                if (!labelEl || !labelEl.getAttribute || !ptmTagModeEnabled()) return;
                const labelId = String(labelEl.getAttribute('data-id') || '');
                if (!/_label$/.test(labelId)) return;
                const symbol = draw.node.querySelector(`[data-type="ptm-symbol"][data-id="${{CSS.escape(labelId.replace(/_label$/, '_symbol'))}}"]`);
                if (!symbol) return;
                const fontSize = Number(labelEl.getAttribute('font-size')) || Number(settings.ptm_label_size) || 10;
                let box = null;
                const hidden = labelEl.style.display === 'none' || labelEl.getAttribute('display') === 'none';
                if (!hidden) {{
                    try {{ box = labelEl.getBBox(); }} catch (_) {{ box = null; }}
                }}
                const usable = box && (box.width > 0 || box.height > 0);
                const left = usable ? box.x + box.width + fontSize * 0.25 : (Number(labelEl.getAttribute('x')) || 0);
                const centerY = usable ? box.y + box.height / 2 : (Number(labelEl.getAttribute('y')) || 0);
                if (String(symbol.localName || '').toLowerCase() === 'image') {{
                    const h = Number(symbol.getAttribute('height')) || fontSize;
                    symbol.setAttribute('x', String(left));
                    symbol.setAttribute('y', String(centerY - h / 2));
                }} else {{
                    let w = fontSize;
                    try {{ w = symbol.getBBox().width || w; }} catch (_) {{}}
                    const x = String(left + w / 2);
                    symbol.setAttribute('x', x);
                    symbol.setAttribute('y', String(centerY));
                    symbol.querySelectorAll('tspan[x]').forEach((tspan) => tspan.setAttribute('x', x));
                }}
                const transform = labelEl.getAttribute('transform');
                if (transform) symbol.setAttribute('transform', transform); else symbol.removeAttribute('transform');
                symbol.setAttribute('data-ptm-tag-icon', '');
            }};
            const pendingPtmTagLabels = new Set();
            let ptmTagIconFrame = null;
            const queuePtmTagIcon = (labelEl) => {{
                pendingPtmTagLabels.add(labelEl);
                if (ptmTagIconFrame) return;
                ptmTagIconFrame = window.requestAnimationFrame(() => {{
                    ptmTagIconFrame = null;
                    const labels = [...pendingPtmTagLabels];
                    pendingPtmTagLabels.clear();
                    labels.forEach(syncPtmTagIcon);
                }});
            }};
            const watchPtmTagIcons = () => {{
                if (!ptmTagModeEnabled() || !window.MutationObserver || !draw?.node) return;
                const labelOf = (node) => {{
                    if (!node || !node.getAttribute) return null;
                    if (node.getAttribute('data-type') === 'ptm-label') return node;
                    const parent = node.parentNode;
                    return parent && parent.getAttribute && parent.getAttribute('data-type') === 'ptm-label' ? parent : null;
                }};
                new MutationObserver((records) => {{
                    records.forEach((record) => {{
                        if (record.type === 'attributes') {{
                            const label = labelOf(record.target);
                            if (label) queuePtmTagIcon(label);
                        }} else {{
                            record.addedNodes.forEach((node) => {{
                                const label = labelOf(node);
                                if (label) queuePtmTagIcon(label);
                                if (node && node.getAttribute && node.getAttribute('data-type') === 'ptm-symbol') {{
                                    const owner = draw.node.querySelector(`[data-type="ptm-label"][data-id="${{CSS.escape(String(node.getAttribute('data-id') || '').replace(/_symbol$/, '_label'))}}"]`);
                                    if (owner) queuePtmTagIcon(owner);
                                }}
                            }});
                        }}
                    }});
                }}).observe(draw.node, {{ subtree: true, childList: true, attributes: true, attributeFilter: ['x', 'y', 'dx', 'dy', 'transform', 'font-size', 'font-family', 'display', 'style'] }});
                draw.node.querySelectorAll('[data-type="ptm-label"]').forEach(queuePtmTagIcon);
            }};
            const createPtmShapeObject = (ptm, centerX, centerY, outlineColor) => {{
                const spec = getPtmRenderSpec(ptm, centerX, centerY);
                const fillColor = entityColor(ptm);
                let shapeObj;
                if (spec.renderShape === 'circle') {{
                    shapeObj = protboxGroup.circle(spec.radius * 2).cx(centerX).cy(centerY).fill(fillColor).stroke({{ color: outlineColor, width: ptmOutlineWidth }});
                }} else if (spec.renderShape === 'diamond' || spec.renderShape === 'hexagon') {{
                    shapeObj = protboxGroup.polygon(mkPtmGeometry.polygon(spec)).fill(fillColor).stroke({{ color: outlineColor, width: ptmOutlineWidth, linejoin: 'round' }});
                }} else {{
                    shapeObj = protboxGroup.rect(spec.width, spec.height).move(spec.left, spec.top).fill(fillColor).stroke({{ color: outlineColor, width: ptmOutlineWidth }});
                    if (spec.renderShape === 'pill') {{
                        shapeObj.attr({{ rx: spec.height / 2, ry: spec.height / 2 }});
                    }}
                }}
                shapeObj.attr({{ 'pointer-events': 'all' }});
                shapeObj.attr({{ 'data-observation-id': ptm.observation_id || '', 'data-dataset-id': ptm.dataset_id || '', 'data-site-label':ptm.label || '', 'data-ptm-shape': spec.nativeShape, 'data-ptm-outline-width':ptmOutlineWidth }});
                return {{ shapeObj, spec }};
            }};
            const clearPtmSegmentEntries = (protboxId, shapeId) => {{
                const entries = elementGroups[protboxId] || (elementGroups[protboxId] = []);
                const retained = entries.filter((entry) => {{
                    const entryShapeId = entry?.element?.attr ? entry.element.attr('data-ptm-shape-id') : null;
                    if (entryShapeId !== shapeId) {{
                        return true;
                    }}
                    try {{
                        entry.element.remove();
                    }} catch (ptmSegErr) {{}}
                    return false;
                }});
                // Spawn retains this array while adding its label and symbol.
                // Keep that reference valid when rebuilding fill segments.
                entries.splice(0, entries.length, ...retained);
                // Also remove any stale DOM parts left by an earlier hide or
                // recovery; group bookkeeping alone cannot discover those.
                draw.find(`[data-ptm-shape-id="${{shapeId}}"]`).forEach(part => part.remove());
            }};
            const makeCirclePtmSegmentPath = (centerX, centerY, radius, side) => {{
                const topY = centerY - radius;
                const bottomY = centerY + radius;
                const sweep = side === 'left' ? 0 : 1;
                return `M ${{centerX}} ${{topY}} A ${{radius}} ${{radius}} 0 0 ${{sweep}} ${{centerX}} ${{bottomY}} L ${{centerX}} ${{topY}} Z`;
            }};
            const makePillEndSegmentPath = (left, top, width, height, side) => {{
                const radius = height / 2;
                const right = left + width;
                const bottom = top + height;
                const centerLeft = left + radius;
                const centerRight = left + width - radius;
                if (side === 'left') {{
                    return `M ${{right}} ${{top}} L ${{centerLeft}} ${{top}} A ${{radius}} ${{radius}} 0 0 0 ${{centerLeft}} ${{bottom}} L ${{right}} ${{bottom}} Z`;
                }}
                return `M ${{left}} ${{top}} L ${{centerRight}} ${{top}} A ${{radius}} ${{radius}} 0 0 1 ${{centerRight}} ${{bottom}} L ${{left}} ${{bottom}} Z`;
            }};
            const makeCircleHalfOutlinePath = (centerX, centerY, radius, side) => {{
                const topY = centerY - radius;
                const bottomY = centerY + radius;
                const sweep = side === 'left' ? 0 : 1;
                return `M ${{centerX}} ${{topY}} A ${{radius}} ${{radius}} 0 0 ${{sweep}} ${{centerX}} ${{bottomY}}`;
            }};
            const makePillSideOutlinePath = (left, top, width, height, side) => {{
                const radius = height / 2;
                const bottom = top + height;
                if (side === 'left') {{
                    const centerLeft = left + radius;
                    return `M ${{centerLeft}} ${{top}} A ${{radius}} ${{radius}} 0 0 0 ${{centerLeft}} ${{bottom}}`;
                }}
                const centerRight = left + width - radius;
                return `M ${{centerRight}} ${{top}} A ${{radius}} ${{radius}} 0 0 1 ${{centerRight}} ${{bottom}}`;
            }};
            const syncPtmShapeSegments = (protboxId, shapeId, ptm, shapeObj) => {{
                if (!protboxId || !shapeId || !shapeObj) return;
                clearPtmSegmentEntries(protboxId, shapeId);
                const segmentCount = temporalModeEnabled() ? getPtmTemporalSegmentCount(ptm) : 1;
                shapeObj.attr('data-comparison-segments', segmentCount > 1 ? segmentCount : null);
                const comparisonIndices = measuredTemporalIndices(ptm);
                if (segmentCount <= 1) {{
                    const colorIndex = temporalModeEnabled() ? comparisonIndices[0] : activeFcIndex;
                    shapeObj.fill(entityColor(ptm, colorIndex));
                    shapeObj.stroke({{ color: entityOutlineColor(ptm, colorIndex), width: ptmOutlineWidth }});
                    return;
                }}
                const center = getPtmShapeCenter(shapeObj);
                const spec = getPtmRenderSpec(ptm, center.x, center.y);
                const polygon = mkPtmGeometry.polygon(spec);
                const segmentWidth = spec.width / segmentCount;
                const protboxRect = draw.findOne(`[data-id="${{protboxId}}"]`);
                const pbX = protboxRect ? protboxRect.x() : 0;
                const pbY = protboxRect ? protboxRect.y() : 0;
                shapeObj.fill('none');
                const hasSegmentedOutline = hasPtmTemporalOutlineData(ptm, segmentCount);
                shapeObj.stroke(hasSegmentedOutline ? {{ color: 'none', width: 0 }} : {{ color: entityOutlineColor(ptm), width: ptmOutlineWidth }});
                const segmentBounds = [];
                for (let idx = 1; idx <= segmentCount; idx += 1) {{
                    const originalIdx = comparisonIndices[idx - 1];
                    const color = entityColor(ptm, originalIdx);
                    let segmentObj = null;
                    const segLeft = spec.left + ((idx - 1) * segmentWidth);
                    const segRight = idx === segmentCount ? (spec.left + spec.width) : (spec.left + (idx * segmentWidth));
                    segmentBounds.push({{ idx: originalIdx, x1: segLeft, x2: segRight }});
                    if (polygon) {{
                        segmentObj = protboxGroup.polygon(mkPtmGeometry.slicePolygon(polygon, segLeft, segRight)).fill(color).stroke({{ color: 'none', width: 0 }});
                    }} else if (spec.renderShape === 'circle') {{
                        segmentObj = protboxGroup.path(mkPtmGeometry.circleSlice(center.x,center.y,spec.radius,segLeft,segRight))
                            .fill(color)
                            .stroke({{ color: 'none', width: 0 }});
                    }} else if (spec.renderShape === 'pill') {{
                        const actualWidth = Math.max(0.5, segRight - segLeft);
                        if (idx === 1) {{
                            segmentObj = protboxGroup.path(makePillEndSegmentPath(segLeft, spec.top, actualWidth, spec.height, 'left'))
                                .fill(color)
                                .stroke({{ color: 'none', width: 0 }});
                        }} else if (idx === segmentCount) {{
                            segmentObj = protboxGroup.path(makePillEndSegmentPath(segLeft, spec.top, actualWidth, spec.height, 'right'))
                                .fill(color)
                                .stroke({{ color: 'none', width: 0 }});
                        }} else {{
                            segmentObj = protboxGroup.rect(actualWidth, spec.height).move(segLeft, spec.top)
                                .fill(color)
                                .stroke({{ color: 'none', width: 0 }});
                        }}
                    }} else {{
                        segmentObj = protboxGroup.rect(Math.max(0.5, segRight - segLeft), spec.height).move(segLeft, spec.top)
                            .fill(color)
                            .stroke({{ color: 'none', width: 0 }});
                    }}
                    if (!segmentObj) continue;
                    segmentObj.attr({{
                        'data-id': `${{shapeId}}_segment_${{idx}}`,
                        'data-type': 'ptm-shape-segment',
                        'data-ptm-shape-id': shapeId,
                        'data-comparison-name': comparisonNames[originalIdx - 1] || '',
                        'pointer-events': 'none'
                    }});
                    try {{
                        if (shapeObj.node?.parentNode && segmentObj.node) {{
                            shapeObj.node.parentNode.insertBefore(segmentObj.node, shapeObj.node);
                        }}
                    }} catch (ptmSegmentOrderErr) {{}}
                    elementGroups[protboxId].push({{
                        element: segmentObj,
                        offsetX: toCoordinateNumber(segmentObj.x && segmentObj.x(), center.x) - pbX,
                        offsetY: toCoordinateNumber(segmentObj.y && segmentObj.y(), center.y) - pbY,
                        jsonX: center.x,
                        jsonY: center.y
                    }});
                }}
                if (hasSegmentedOutline && ptmOutlineWidth > 0) {{
                    const pushOutline = (outlineObj, nodeId) => {{
                        if (!outlineObj) return;
                        outlineObj.attr({{
                            'data-id': nodeId,
                            'data-type': 'ptm-shape-outline',
                            'data-ptm-shape-id': shapeId,
                            'pointer-events': 'none'
                        }});
                        try {{
                            if (shapeObj.node?.parentNode && outlineObj.node) {{
                                shapeObj.node.parentNode.appendChild(outlineObj.node);
                            }}
                        }} catch (ptmOutlineOrderErr) {{}}
                        elementGroups[protboxId].push({{
                            element: outlineObj,
                            offsetX: center.x - pbX,
                            offsetY: center.y - pbY,
                            jsonX: center.x,
                            jsonY: center.y
                        }});
                    }};
                    if (polygon) {{
                        segmentBounds.forEach(segment => pushOutline(
                            protboxGroup.path(mkPtmGeometry.sliceBoundary(polygon, segment.x1, segment.x2)).fill('none').stroke({{ color: entityOutlineColor(ptm, segment.idx), width: ptmOutlineWidth, linejoin: 'round' }}),
                            `${{shapeId}}_outline_${{segment.idx}}`
                        ));
                    }} else if (spec.renderShape === 'circle' && segmentCount === 2) {{
                        for (let idx = 1; idx <= 2; idx += 1) {{
                            pushOutline(
                                protboxGroup.path(makeCircleHalfOutlinePath(center.x, center.y, spec.radius, idx === 1 ? 'left' : 'right'))
                                    .fill('none')
                                    .stroke({{ color: entityOutlineColor(ptm, comparisonIndices[idx - 1]), width: ptmOutlineWidth, linecap: 'butt', linejoin: 'round' }}),
                                `${{shapeId}}_outline_${{idx}}`
                            );
                        }}
                    }} else if (spec.renderShape === 'circle') {{
                        segmentBounds.forEach(segment => pushOutline(
                            protboxGroup.path(mkPtmGeometry.circleSlice(center.x,center.y,spec.radius,segment.x1,segment.x2,true)).fill('none').stroke({{color:entityOutlineColor(ptm,segment.idx),width:ptmOutlineWidth,linecap:'butt'}}),
                            `${{shapeId}}_outline_${{segment.idx}}`
                        ));
                    }} else if (spec.renderShape === 'pill') {{
                        const radius = spec.height / 2;
                        const straightLeft = spec.left + radius;
                        const straightRight = spec.left + spec.width - radius;
                        segmentBounds.forEach((segment) => {{
                            const color = entityOutlineColor(ptm, segment.idx);
                            const topStart = Math.max(straightLeft, segment.x1);
                            const topEnd = Math.min(straightRight, segment.x2);
                            if (topEnd > topStart) {{
                                pushOutline(
                                    protboxGroup.line(topStart, spec.top, topEnd, spec.top)
                                        .stroke({{ color, width: ptmOutlineWidth, linecap: 'butt', linejoin: 'round' }}),
                                    `${{shapeId}}_outline_top_${{segment.idx}}`
                                );
                                pushOutline(
                                    protboxGroup.line(topStart, spec.top + spec.height, topEnd, spec.top + spec.height)
                                        .stroke({{ color, width: ptmOutlineWidth, linecap: 'butt', linejoin: 'round' }}),
                                    `${{shapeId}}_outline_bottom_${{segment.idx}}`
                                );
                            }}
                        }});
                        pushOutline(
                            protboxGroup.path(makePillSideOutlinePath(spec.left, spec.top, spec.width, spec.height, 'left'))
                                .fill('none')
                                .stroke({{ color: entityOutlineColor(ptm, comparisonIndices[0]), width: ptmOutlineWidth, linecap: 'butt', linejoin: 'round' }}),
                            `${{shapeId}}_outline_left`
                        );
                        pushOutline(
                            protboxGroup.path(makePillSideOutlinePath(spec.left, spec.top, spec.width, spec.height, 'right'))
                                .fill('none')
                                .stroke({{ color: entityOutlineColor(ptm, comparisonIndices[segmentCount - 1]), width: ptmOutlineWidth, linecap: 'butt', linejoin: 'round' }}),
                            `${{shapeId}}_outline_right`
                        );
                    }} else {{
                        segmentBounds.forEach((segment) => {{
                            const color = entityOutlineColor(ptm, segment.idx);
                            pushOutline(
                                protboxGroup.line(segment.x1, spec.top, segment.x2, spec.top)
                                    .stroke({{ color, width: ptmOutlineWidth, linecap: 'butt', linejoin: 'miter' }}),
                                `${{shapeId}}_outline_top_${{segment.idx}}`
                            );
                            pushOutline(
                                protboxGroup.line(segment.x1, spec.top + spec.height, segment.x2, spec.top + spec.height)
                                    .stroke({{ color, width: ptmOutlineWidth, linecap: 'butt', linejoin: 'miter' }}),
                                `${{shapeId}}_outline_bottom_${{segment.idx}}`
                            );
                        }});
                        pushOutline(
                            protboxGroup.line(spec.left, spec.top, spec.left, spec.top + spec.height)
                                .stroke({{ color: entityOutlineColor(ptm, comparisonIndices[0]), width: ptmOutlineWidth, linecap: 'butt', linejoin: 'miter' }}),
                            `${{shapeId}}_outline_left`
                        );
                        pushOutline(
                            protboxGroup.line(spec.left + spec.width, spec.top, spec.left + spec.width, spec.top + spec.height)
                                .stroke({{ color: entityOutlineColor(ptm, comparisonIndices[segmentCount - 1]), width: ptmOutlineWidth, linecap: 'butt', linejoin: 'miter' }}),
                            `${{shapeId}}_outline_right`
                        );
                    }}
                }}
                // A dragged protbox rebuilds its comparison pieces. Apply the
                // current shape scale immediately so new fills and outlines
                // keep covering the resized PTM body during that drag.
                const currentScale = Number(activeAppearance && activeAppearance.ptm_scale || 100) / 100;
                if (Number.isFinite(currentScale) && Math.abs(currentScale - 1) > 0.001) {{
                    const scaledCenter = getPtmShapeCenter(shapeObj);
                    draw.find(`[data-ptm-shape-id="${{shapeId}}"]`).forEach(part => {{
                        const role = String(part.attr('data-type') || '');
                        if (role === 'ptm-shape-segment' || role === 'ptm-shape-outline') {{
                            setAppearanceScaleTransform(part.node, currentScale, scaledCenter.x, scaledCenter.y);
                        }}
                    }});
                }}
                if (!shouldUseInternalTemporalPtmText(ptm)) {{
                    return;
                }}
                const showLabel = overlayState.ptms !== false && overlayState.ptmLabels !== false;
                const showSymbol = overlayState.ptms !== false && overlayState.ptmSymbols !== false;
                const residueText = String(ptm?.label || '').trim();
                const symbolText = String(ptm?.symbol || '').trim();
                const symbolIcon = String(ptm?.symbol_icon || '').trim();
                const centerX = spec.centerX;
                const centerY = spec.centerY;
                // Label on the left, icon on the right, centred together in the PTM (mkPtmTagLayout.centerPair).
                const keepInShapeOrder = (node) => {{
                    try {{
                        if (shapeObj.node?.parentNode && node) shapeObj.node.parentNode.appendChild(node);
                    }} catch (internalTextOrderErr) {{}}
                }};
                const makeInternalText = (nodeId, dtype, textValue, fontSize, fillColor) => {{
                    const textNode = protboxGroup.text(textValue)
                        .font({{
                            size: fontSize,
                            family: dtype === 'ptm-internal-symbol' ? (ptm.symbol_font || settings.ptm_label_font || 'Arial') : (settings.ptm_label_font || 'Arial'),
                            anchor: 'start',
                            leading: '1.2em'
                        }})
                        .fill(fillColor)
                        .attr({{
                            'data-id': nodeId,
                            'data-type': dtype,
                            'data-ptm-shape-id': shapeId,
                            'pointer-events': 'none'
                        }});
                    textNode.attr({{ x: centerX, y: centerY + (fontSize * 0.35) }});
                    keepInShapeOrder(textNode.node);
                    return textNode;
                }};
                const hasSymbol = showSymbol && (symbolIcon || symbolText);
                let labelItem = null;
                let symbolItem = null;
                if (showLabel && residueText) {{
                    const residueFontSize = Math.max(5, Math.min(spec.height * 0.68, hasSymbol ? (spec.width * 0.2) : (spec.width * 0.4), Number(settings.ptm_label_size || 10)));
                    labelItem = makeInternalText(
                        `${{shapeId}}_internal_label`,
                        'ptm-internal-label',
                        residueText,
                        residueFontSize,
                        Array.isArray(ptm.label_color) && ptm.label_color.length === 3 ? `rgb(${{ptm.label_color.join(',')}})` : 'black'
                    );
                }}
                if (showSymbol && symbolIcon) {{
                    const iconSize = Math.max(7, Math.min(spec.height * 0.8, (spec.width * (residueText ? 0.38 : 0.62))));
                    symbolItem = protboxGroup.image(symbolIcon)
                        .size(iconSize, iconSize)
                        .move(centerX - (iconSize / 2), centerY - (iconSize / 2))
                        .attr({{
                            'data-id': `${{shapeId}}_internal_symbol`,
                            'data-type': 'ptm-internal-symbol',
                            'data-ptm-shape-id': shapeId,
                            'pointer-events': 'none'
                        }});
                    keepInShapeOrder(symbolItem.node);
                }} else if (showSymbol && symbolText) {{
                    const symbolFontSize = Math.max(6, Math.min(spec.height * 0.72, residueText ? (spec.width * 0.22) : (spec.width * 0.42), Number(ptm.symbol_size || settings.ptm_label_size || 10)));
                    symbolItem = makeInternalText(
                        `${{shapeId}}_internal_symbol`,
                        'ptm-internal-symbol',
                        symbolText,
                        symbolFontSize,
                        Array.isArray(ptm.symbol_color) && ptm.symbol_color.length === 3 ? `rgb(${{ptm.symbol_color.join(',')}})` : 'black'
                    );
                }}
                mkPtmTagLayout.centerPair(labelItem && labelItem.node, symbolItem && symbolItem.node, centerX, centerY);
                [labelItem, symbolItem].forEach((item) => {{
                    if (!item) return;
                    const itemX = Number(item.node.getAttribute('x')) || centerX;
                    elementGroups[protboxId].push({{
                        element: item,
                        offsetX: itemX - pbX,
                        offsetY: centerY - pbY,
                        jsonX: itemX,
                        jsonY: centerY
                    }});
                }});
            }};
            // Re-centre every internal label + icon pair on its PTM shape (after appearance or visibility changes).
            const recenterInternalPtmPairs = () => {{
                const shapeIds = new Set();
                draw.node.querySelectorAll('[data-type="ptm-internal-label"], [data-type="ptm-internal-symbol"]').forEach((el) => {{
                    const id = el.getAttribute('data-ptm-shape-id');
                    if (id) shapeIds.add(id);
                }});
                shapeIds.forEach((id) => {{
                    const escaped = CSS.escape(id);
                    const shapeEl = draw.node.querySelector(`[data-id="${{escaped}}"][data-type="ptm-shape"]`);
                    if (!shapeEl) return;
                    const center = getPtmShapeCenter(SVG.adopt(shapeEl));
                    mkPtmTagLayout.centerPair(
                        draw.node.querySelector(`[data-type="ptm-internal-label"][data-ptm-shape-id="${{escaped}}"]`),
                        draw.node.querySelector(`[data-type="ptm-internal-symbol"][data-ptm-shape-id="${{escaped}}"]`),
                        center.x,
                        center.y
                    );
                }});
            }};
            const trackableMoveTypes = new Set(['prot-box','group','ptm-shape','ptm-label','ptm-symbol','compound','text-box','figure-key','arrow','arrow-start','arrow-end','arrow-mid']);
            const toCoordinateNumber = (value, fallback = 0) => {{
                const num = Number(value);
                return Number.isFinite(num) ? num : fallback;
            }};
            const elementByIdCache = new Map();
            const ensureElementForId = (elementId) => {{
                if (!elementId) return null;
                const key = String(elementId);
                const cached = elementByIdCache.get(key);
                if (cached && cached.node && cached.node.isConnected) {{
                    return cached;
                }}
                const found = draw.find(`[data-id="${{key}}"]`)[0] || null;
                if (found && found.node && found.node.isConnected) {{
                    elementByIdCache.set(key, found);
                }} else {{
                    elementByIdCache.delete(key);
                }}
                return found;
            }};
            const applyPositionForEntry = (entry, which = 'before') => {{
                if (!entry) return;
                const pos = entry[which];
                if (!pos) return;
                const el = ensureElementForId(entry.id);
                if (!el) return;
                if (entry.type === 'prot-box') {{
                    const rect = el;
                    const curX = toCoordinateNumber(rect.x && rect.x());
                    const curY = toCoordinateNumber(rect.y && rect.y());
                    const dx = pos.x - curX;
                    const dy = pos.y - curY;
                    const handleVisit = new Set();
                    const delta = translateProtbox(entry.id, dx, dy, {{ rect, skipRectMove: false }}, handleVisit) || {{ dx, dy }};
                    propagateLinkedMove(entry.id, delta.dx, delta.dy, new Set([entry.id]), handleVisit);
                    cleanupBrokenLinks();
                    refreshGroupsForProtbox(entry.id);
                    if (entry.attached && entry.attached[which]) {{
                        reattachArrowPayloads(entry.attached[which]);
                        rebuildAttachmentsIndex();
                        updateArrowPositions(entry.id, 'North');
                        updateArrowPositions(entry.id, 'South');
                        updateArrowPositions(entry.id, 'East');
                        updateArrowPositions(entry.id, 'West');
                    }}
                    return;
                }}
                if (entry.type === 'text-box') {{
                    const tb = findTextBlockByDomId(entry.id);
                    if (tb) {{
                        tb.x = toCoordinateNumber(pos.x, tb.x);
                        tb.y = toCoordinateNumber(pos.y, tb.y);
                        applyTextBoxLayout(entry.id, tb);
                        return;
                    }}
                }}
                if (entry.type === 'arrow') {{
                    const arrowData = getArrowById(entry.id);
                    if (arrowData) {{
                        arrowData.x1 = toCoordinateNumber(pos.x, arrowData.x1);
                        arrowData.y1 = toCoordinateNumber(pos.y, arrowData.y1);
                        arrowData.x2 = toCoordinateNumber(pos.x2, arrowData.x2);
                        arrowData.y2 = toCoordinateNumber(pos.y2, arrowData.y2);
                        refreshArrowGeometry(entry.id);
                        return;
                    }}
                }}
                if (entry.type === 'arrow-start' || entry.type === 'arrow-end' || entry.type === 'arrow-mid') {{
                    const arrowId = String(entry.id || '').replace(/_(start|end|mid)$/, '');
                    const arrowData = getArrowById(arrowId);
                    if (arrowData) {{
                        if (entry.type === 'arrow-start') {{
                            arrowData.x1 = toCoordinateNumber(pos.x, arrowData.x1);
                            arrowData.y1 = toCoordinateNumber(pos.y, arrowData.y1);
                            if (!isArrowBent(arrowData)) arrowData.control_points = [];
                        }} else if (entry.type === 'arrow-end') {{
                            arrowData.x2 = toCoordinateNumber(pos.x, arrowData.x2);
                            arrowData.y2 = toCoordinateNumber(pos.y, arrowData.y2);
                            if (!isArrowBent(arrowData)) arrowData.control_points = [];
                        }} else {{
                            setArrowBentState(arrowData, true, {{
                                x: toCoordinateNumber(pos.x, getArrowMidpoint(arrowData).x),
                                y: toCoordinateNumber(pos.y, getArrowMidpoint(arrowData).y),
                            }});
                        }}
                        refreshArrowGeometry(arrowId);
                        return;
                    }}
                }}
                if (entry.type === 'ptm-shape' || entry.type === 'ptm-label' || entry.type === 'ptm-symbol') {{
                    if (entry.type === 'ptm-shape') {{
                        if (pos.posKey) {{
                            el.attr && el.attr('data-pos-key', pos.posKey);
                        }} else {{
                            try {{ el.node.removeAttribute('data-pos-key'); }} catch (ignore) {{}}
                        }}
                    }}
                }}
                if (typeof el.x === 'function' && typeof el.y === 'function') {{
                    el.move(pos.x, pos.y);
                }} else if (typeof el.cx === 'function') {{
                    el.cx(pos.x);
                    el.cy(pos.y);
                }}
            }};
            const captureElementPosition = (element, type) => {{
                if (!element) return null;
                if (type === 'prot-box') {{
                    return {{
                        x: toCoordinateNumber(element.x && element.x()),
                        y: toCoordinateNumber(element.y && element.y()),
                        width: toCoordinateNumber(element.width && element.width()),
                        height: toCoordinateNumber(element.height && element.height())
                    }};
                }}
                if (type === 'arrow') {{
                    const readAttr = (attr) => toCoordinateNumber(element.attr ? element.attr(attr) : null, 0);
                    return {{
                        x: readAttr('x1'),
                        y: readAttr('y1'),
                        x2: readAttr('x2'),
                        y2: readAttr('y2')
                    }};
                }}
                if (type === 'arrow-start' || type === 'arrow-end' || type === 'arrow-mid') {{
                    if (typeof element.cx === 'function' && typeof element.cy === 'function') {{
                        return {{
                            x: toCoordinateNumber(element.cx()),
                            y: toCoordinateNumber(element.cy())
                        }};
                    }}
                }}
                if (type === 'ptm-shape') {{
                    const center = getPtmShapeCenter(element);
                    return {{
                        x: center.x,
                        y: center.y,
                        posKey: element.attr ? element.attr('data-pos-key') || null : null
                    }};
                }}
                if (typeof element.x === 'function') {{
                    return {{
                        x: toCoordinateNumber(element.x()),
                        y: toCoordinateNumber(element.y())
                    }};
                }}
                if (typeof element.cx === 'function') {{
                    return {{
                        x: toCoordinateNumber(element.cx()),
                        y: toCoordinateNumber(element.cy())
                    }};
                }}
                return null;
            }};
            const positionsDiffer = (a, b) => {{
                if (!a || !b) return false;
                if (Math.abs(a.x - b.x) > 0.4 || Math.abs(a.y - b.y) > 0.4) return true;
                if ((a.x2 !== undefined || b.x2 !== undefined) && (Math.abs((a.x2 || 0) - (b.x2 || 0)) > 0.4)) return true;
                if ((a.y2 !== undefined || b.y2 !== undefined) && (Math.abs((a.y2 || 0) - (b.y2 || 0)) > 0.4)) return true;
                if ((a.posKey || null) !== (b.posKey || null)) return true;
                return false;
            }};
            const runWithTemporarySelection = (element, type, id, protboxId, fn) => {{
                if (!element || typeof fn !== 'function') return;
                const prevSelected = selectedElement;
                const prevType = selectedType;
                const prevId = selectedId;
                const prevProtbox = selectedProtboxId;
                const prevVisual = selectedVisual;
                try {{
                    let resolvedElement = element;
                    let resolvedVisual = null;
                    if (type === 'arrow' && id) {{
                        resolvedVisual = draw.find(`[data-id="${{id}}"]`)[0] || null;
                        const hit = draw.find(`[data-id="${{id}}_hit"]`)[0];
                        if (hit) {{
                            resolvedElement = hit;
                        }} else if (resolvedVisual) {{
                            resolvedElement = resolvedVisual;
                        }}
                    }}
                    selectedElement = resolvedElement;
                    selectedType = type;
                    selectedId = id;
                    selectedProtboxId = protboxId || null;
                    selectedVisual = resolvedVisual;
                    fn();
                }} finally {{
                    selectedElement = prevSelected;
                    selectedType = prevType;
                    selectedId = prevId;
                    selectedProtboxId = prevProtbox;
                    selectedVisual = prevVisual;
                }}
            }};
            const cloneData = (payload) => {{
                if (!payload) return null;
                try {{
                    return JSON.parse(JSON.stringify(payload));
                }} catch (err) {{
                    console.warn('mkHistory: clone failed', err);
                    return null;
                }}
            }};
            const resolveLabelCenteringFromElement = (element) => {{
                if (!element || !element.attr) return 'center';
                const anchorAttr = element.attr('text-anchor');
                if (anchorAttr === 'start') return 'left';
                if (anchorAttr === 'end') return 'right';
                return 'center';
            }};
            const captureArrowSnapshot = (arrowId) => {{
                if (!arrowId) return null;
                const arrowElement = draw.find(`[data-id="${{arrowId}}"]`)[0];
                if (!arrowElement) return null;
                const readCoord = (attr) => parseFloat(arrowElement.attr(attr) || 0);
                return {{
                    arrowId,
                    x1: readCoord('x1'),
                    y1: readCoord('y1'),
                    x2: readCoord('x2'),
                    y2: readCoord('y2'),
                    lineType: arrowElement.attr('data-line-type') || 'arrow',
                }};
            }};
            const captureAttachedArrowSnapshots = (protboxId) => {{
                if (!protboxId) return [];
                const seen = new Set();
                const snapshots = [];
                const capture = (arrowId, endType) => {{
                    if (!arrowId || !endType) return;
                    const key = `${{arrowId}}_${{endType}}`;
                    if (seen.has(key)) return;
                    seen.add(key);
                    const arrowElement = draw.find(`[data-id="${{arrowId}}"]`)[0];
                    if (!arrowElement) return;
                    const coordXAttr = endType === 'start' ? 'x1' : 'x2';
                    const coordYAttr = endType === 'start' ? 'y1' : 'y2';
                    snapshots.push({{
                        arrowId,
                        endType,
                        x: toCoordinateNumber(arrowElement.attr(coordXAttr), 0),
                        y: toCoordinateNumber(arrowElement.attr(coordYAttr), 0),
                        lineType: arrowElement.attr('data-line-type') || 'arrow'
                    }});
                }};
                Object.values(attachments[protboxId] || {{}}).forEach(sideAttachments => {{
                    sideAttachments.forEach(att => {{
                        const arrowId = att?.arrowId;
                        const endType = att?.type;
                        capture(arrowId, endType);
                    }});
                }});
                arrows.forEach((arrow, index) => {{
                    if (!arrow) return;
                    const arrowId = arrowIdFromIndex(index);
                    if (normalizeProtboxId(arrow.protbox_id_1) === normalizeProtboxId(protboxId) && !arrow.protbox_id_1_side) capture(arrowId, 'start');
                    if (normalizeProtboxId(arrow.protbox_id_2) === normalizeProtboxId(protboxId) && !arrow.protbox_id_2_side) capture(arrowId, 'end');
                }});
                return snapshots;
            }};
            const restoreArrowSnapshots = (snapshots) => {{
                if (!Array.isArray(snapshots) || !snapshots.length) return;
                snapshots.forEach(snap => {{
                    if (!snap?.arrowId) return;
                    const arrowData = getArrowById(snap.arrowId);
                    if (!arrowData) return;
                    let x1 = toCoordinateNumber(arrowData.x1, 0);
                    let y1 = toCoordinateNumber(arrowData.y1, 0);
                    let x2 = toCoordinateNumber(arrowData.x2, 0);
                    let y2 = toCoordinateNumber(arrowData.y2, 0);
                    let appliedPartial = false;
                    if (typeof snap.endType === 'string') {{
                        if (snap.endType === 'start') {{
                            x1 = toCoordinateNumber(snap.x, x1);
                            y1 = toCoordinateNumber(snap.y, y1);
                            appliedPartial = true;
                        }} else if (snap.endType === 'end') {{
                            x2 = toCoordinateNumber(snap.x, x2);
                            y2 = toCoordinateNumber(snap.y, y2);
                            appliedPartial = true;
                        }}
                    }}
                    if (!appliedPartial) {{
                        x1 = toCoordinateNumber(snap.x1, x1);
                        y1 = toCoordinateNumber(snap.y1, y1);
                        x2 = toCoordinateNumber(snap.x2, x2);
                        y2 = toCoordinateNumber(snap.y2, y2);
                    }}
                    arrowData.x1 = x1;
                    arrowData.y1 = y1;
                    arrowData.x2 = x2;
                    arrowData.y2 = y2;
                    refreshArrowGeometry(snap.arrowId);
                }});
            }};
            const restoreArrowSnapshot = (snapshot, insertIndex = arrows.length) => {{
                if (!snapshot) return null;
                const clone = cloneData(snapshot);
                if (!clone) return null;
                const safeIndex = Math.max(0, insertIndex);
                while (arrows.length <= safeIndex) arrows.push(null);
                arrows[safeIndex] = clone;
                drawArrows([clone], {{ force: true }});
                rebuildAttachmentsIndex();
                if (clone.protbox_id_1 && clone.protbox_id_1_side) updateArrowPositions(clone.protbox_id_1, clone.protbox_id_1_side);
                if (clone.protbox_id_2 && clone.protbox_id_2_side) updateArrowPositions(clone.protbox_id_2, clone.protbox_id_2_side);
                const aid = arrowIdFromIndex(safeIndex);
                updateAttachedArrows(aid, 'start');
                updateAttachedArrows(aid, 'end');
                return clone;
            }};
            const warmMovableElements = () => {{
                let warmed = false;
                const nodes = draw.find('[data-id]');
                const queue = [];
                nodes.forEach(el => {{
                    const elementId = el?.attr ? el.attr('data-id') : null;
                    const elementType = el?.attr ? el.attr('data-type') : null;
                    if (!elementId || !elementType) return;
                    if (!trackableMoveTypes.has(elementType) && elementType !== 'prot-label') return;
                    queue.push({{ elementId, elementType }});
                }});
                const pump = (startIdx = 0) => {{
                    const endIdx = Math.min(startIdx + 24, queue.length);
                    for (let idx = startIdx; idx < endIdx; idx += 1) {{
                        const item = queue[idx];
                        const element = ensureElementForId(item.elementId);
                        if (!element) continue;
                        if (trackableMoveTypes.has(item.elementType)) {{
                            captureElementPosition(element, item.elementType);
                        }} else if (item.elementType === 'prot-label') {{
                            try {{
                                if (typeof element.bbox === 'function') element.bbox();
                            }} catch (err) {{}}
                        }}
                    }}
                    if (endIdx < queue.length) {{
                        window.requestAnimationFrame(() => pump(endIdx));
                    }}
                }};
                return () => {{
                    if (warmed) return;
                    warmed = true;
                    window.requestAnimationFrame(() => pump(0));
                }};
            }};
            const createHistoryManager = () => {{
                const undoStack = [];
                const redoStack = [];
                let suppress = false;
                let activeMove = null;
                let undoButton = null;
                let redoButton = null;
                const emitHistoryState = () => {{
                    document.dispatchEvent(new CustomEvent('mk-viewer-history-state', {{
                        detail: {{ key: exportKey, canUndo: !!undoStack.length, canRedo: !!redoStack.length }}
                    }}));
                }};
                const detachButtons = () => {{
                    if (undoButton) {{
                        undoButton.removeEventListener('click', undoAction);
                        undoButton = null;
                    }}
                    if (redoButton) {{
                        redoButton.removeEventListener('click', redoAction);
                        redoButton = null;
                    }}
                }};
                const updateButtons = () => {{
                    if (undoButton) undoButton.disabled = !undoStack.length;
                    if (redoButton) redoButton.disabled = !redoStack.length;
                    emitHistoryState();
                }};
                const applyMoveEntry = (entry, direction) => {{
                    const target = direction === 'undo' ? entry.before : entry.after;
                    const element = ensureElementForId(entry.id);
                    if (!element || !target) return;
                    runWithTemporarySelection(element, entry.targetType, entry.id, entry.protboxId, () => {{
                        suppress = true;
                        try {{
                            const current = captureElementPosition(element, entry.targetType);
                            if (!current) return;
                            const deltaX = target.x - current.x;
                            const deltaY = target.y - current.y;
                            if (Math.abs(deltaX) > 0.05 || Math.abs(deltaY) > 0.05) {{
                                moveSelectedElement(deltaX, deltaY);
                            }}
                            if (entry.targetType === 'ptm-shape') {{
                                if (target.posKey) {{
                                    element.attr && element.attr('data-pos-key', target.posKey);
                                }} else if (element.attr) {{
                                    element.attr('data-pos-key', null);
                                    try {{ element.node.removeAttribute('data-pos-key'); }} catch (ignore) {{}}
                                }}
                            }}
                        }} finally {{
                            suppress = false;
                        }}
                    }});
                    if (entry.attachedArrows) {{
                        const snaps = direction === 'undo' ? entry.attachedArrows.before : entry.attachedArrows.after;
                        restoreArrowSnapshots(snaps);
                    }}
                }};
                const applyEntry = (entry, direction) => {{
                    if (!entry) return;
                    if (entry.kind === 'move') {{
                        applyMoveEntry(entry, direction);
                        return;
                    }}
                    if (entry.handlers) {{
                        const handler = direction === 'undo' ? entry.handlers.undo : entry.handlers.redo;
                        if (typeof handler === 'function') {{
                            handler();
                        }}
                    }}
                }};
                const recordAction = (entry) => {{
                    if (!entry) return;
                    undoStack.push(entry);
                    redoStack.length = 0;
                    updateButtons();
                }};
                const undoAction = () => {{
                    if (!undoStack.length) return;
                    const entry = undoStack.pop();
                    suppress = true;
                    try {{
                        applyEntry(entry, 'undo');
                    }} catch (err) {{
                        console.error('mkHistory undo failed', err, entry);
                        undoStack.push(entry);
                        return;
                    }} finally {{
                        suppress = false;
                    }}
                    redoStack.push(entry);
                    updateButtons();
                }};
                const redoAction = () => {{
                    if (!redoStack.length) return;
                    const entry = redoStack.pop();
                    suppress = true;
                    try {{
                        applyEntry(entry, 'redo');
                    }} catch (err) {{
                        console.error('mkHistory redo failed', err, entry);
                        redoStack.push(entry);
                        return;
                    }} finally {{
                        suppress = false;
                    }}
                    undoStack.push(entry);
                    updateButtons();
                }};
                const beginMoveSession = (meta) => {{
                    if (suppress || !meta || !trackableMoveTypes.has(meta.type)) return;
                    const element = meta.element || ensureElementForId(meta.id);
                    if (!element) return;
                    const before = captureElementPosition(element, meta.type);
                    const attachedBefore = (meta.type === 'prot-box' && meta.protboxId) ? captureAttachedArrowSnapshots(meta.protboxId) : null;
                    activeMove = before ? {{
                        kind: 'move',
                        targetType: meta.type,
                        id: meta.id,
                        protboxId: meta.protboxId || null,
                        before,
                        attachedArrows: attachedBefore ? {{ before: attachedBefore }} : null,
                    }} : null;
                }};
                const finalizeMoveSession = () => {{
                    if (!activeMove) return;
                    const element = ensureElementForId(activeMove.id);
                    const after = element ? captureElementPosition(element, activeMove.targetType) : null;
                    if (!after || !positionsDiffer(activeMove.before, after)) {{
                        activeMove = null;
                        return;
                    }}
                    const entry = {{
                        kind: 'move',
                        targetType: activeMove.targetType,
                        id: activeMove.id,
                        protboxId: activeMove.protboxId,
                        before: activeMove.before,
                        after
                    }};
                    if (activeMove.attachedArrows && activeMove.protboxId) {{
                        const afterSnapshots = captureAttachedArrowSnapshots(activeMove.protboxId);
                        const beforeSnapshots = activeMove.attachedArrows.before || [];
                        if ((beforeSnapshots && beforeSnapshots.length) || (afterSnapshots && afterSnapshots.length)) {{
                            entry.attachedArrows = {{
                                before: beforeSnapshots,
                                after: afterSnapshots
                            }};
                        }}
                    }}
                    recordAction(entry);
                    activeMove = null;
                }};
                const captureInstantMove = (meta, mover) => {{
                    if (!meta || typeof mover !== 'function' || !trackableMoveTypes.has(meta.type)) {{
                        mover && mover();
                        return;
                    }}
                    const element = meta.element || ensureElementForId(meta.id);
                    if (!element) {{
                        mover();
                        return;
                    }}
                    const before = captureElementPosition(element, meta.type);
                    let attachedSnapshots = null;
                    if (meta.type === 'prot-box' && meta.protboxId) {{
                        attachedSnapshots = {{ before: captureAttachedArrowSnapshots(meta.protboxId) }};
                    }}
                    suppress = true;
                    try {{
                        mover();
                    }} finally {{
                        suppress = false;
                    }}
                    const after = captureElementPosition(element, meta.type);
                    if (!before || !after || !positionsDiffer(before, after)) {{
                        return;
                    }}
                    if (attachedSnapshots && meta.protboxId) {{
                        attachedSnapshots.after = captureAttachedArrowSnapshots(meta.protboxId);
                        const beforeCount = attachedSnapshots.before ? attachedSnapshots.before.length : 0;
                        const afterCount = attachedSnapshots.after ? attachedSnapshots.after.length : 0;
                        if (!beforeCount && !afterCount) {{
                            attachedSnapshots = null;
                        }}
                    }}
                    const entry = {{
                        kind: 'move',
                        targetType: meta.type,
                        id: meta.id,
                        protboxId: meta.protboxId || null,
                        before,
                        after
                    }};
                    if (attachedSnapshots) {{
                        entry.attachedArrows = attachedSnapshots;
                    }}
                    recordAction(entry);
                }};
                const runWithoutRecording = (fn) => {{
                    if (suppress || typeof fn !== 'function') {{
                        return fn?.();
                    }}
                    suppress = true;
                    try {{
                        return fn();
                    }} finally {{
                        suppress = false;
                    }}
                }};
                const attachButtons = (buttons = {{}}) => {{
                    if (buttons.undo) {{
                        if (undoButton) undoButton.removeEventListener('click', undoAction);
                        undoButton = buttons.undo;
                        undoButton.addEventListener('click', undoAction);
                    }}
                    if (buttons.redo) {{
                        if (redoButton) redoButton.removeEventListener('click', redoAction);
                        redoButton = buttons.redo;
                        redoButton.addEventListener('click', redoAction);
                    }}
                    updateButtons();
                }};
                const dispose = () => {{
                    detachButtons();
                    undoStack.length = 0;
                    redoStack.length = 0;
                    activeMove = null;
                }};
                return {{
                    beginMoveSession,
                    finalizeMoveSession,
                    captureInstantMove,
                    runWithoutRecording,
                    attachButtons,
                    recordAction,
                    undo: undoAction,
                    redo: redoAction,
                    isSuppressed: () => suppress,
                    getState: () => ({{ canUndo: !!undoStack.length, canRedo: !!redoStack.length }}),
                    dispose
                }};
            }};

            // Keep each viewer's tooltip in its own container across tab changes.
            let tooltip = container.querySelector('.mk-viewer-tooltip');
            if (!tooltip) {{
                tooltip = document.createElement('div');
                tooltip.className = 'mk-viewer-tooltip';
            }}
            // offsets (in px) for tooltip and context menus to position them near the cursor
            // negative Y values move the element upward relative to the cursor
            // increase negative Y offsets to move elements further up
            // adjusted: make tooltips appear higher (more negative Y)
            const tooltipOffsetX = 6, tooltipOffsetY = -36, menuOffsetX = 4, menuOffsetY = -24;
            const toContainerPosition = (evt) => {{
                const point = evt && evt.touches && evt.touches[0] ? evt.touches[0] : evt;
                if (!point) {{
                    return {{ x: 0, y: 0 }};
                }}
                const rect = container.getBoundingClientRect();
                const scrollLeft = container.scrollLeft || 0;
                const scrollTop = container.scrollTop || 0;
                return {{
                    x: (point.clientX - rect.left) + scrollLeft,
                    y: (point.clientY - rect.top) + scrollTop,
                }};
            }};
            const removeExistingContextMenu = () => {{
                const activeMenu = document.querySelector('.context-menu');
                if (activeMenu) activeMenu.remove();
            }};
            const showPtmContextMenu = (evt, protboxId, meta) => {{
                if (!meta || !meta.uniprot || !meta.ptmKey || !protboxId) {{
                    return;
                }}
                evt.preventDefault();
                removeExistingContextMenu();
                const menu = document.createElement('div');
                menu.className = 'context-menu';
                menu.style.position = 'absolute';
                const menuPos = toContainerPosition(evt);
                menu.style.left = `${{menuPos.x + menuOffsetX}}px`;
                menu.style.top = `${{menuPos.y + menuOffsetY}}px`;
                menu.style.backgroundColor = 'white';
                menu.style.border = '1px solid #ccc';
                menu.style.padding = '2px 0';
                menu.style.fontSize = '12px';
                menu.style.zIndex = '1000';
                const removeItem = document.createElement('div');
                removeItem.textContent = 'Remove';
                removeItem.style.padding = '4px 8px';
                removeItem.style.cursor = 'pointer';
                const cleanupMenu = () => {{
                    if (menu.parentNode) menu.remove();
                    document.removeEventListener('click', cleanupMenu);
                }};
                removeItem.addEventListener('click', () => {{
                    deletePtmFromProtbox(protboxId, meta);
                    cleanupMenu();
                }});
                const isKsActive = !!document.querySelector('#bookmark_selector a.nav-link.active[data-value="ks"]');
                if (isKsActive) {{
                    const showKinItem = document.createElement('div');
                    showKinItem.textContent = "Show Substrate's Kinases";
                    showKinItem.style.padding = '4px 8px';
                    showKinItem.style.cursor = 'pointer';
                    showKinItem.addEventListener('click', () => {{
                        try {{
                            Shiny.setInputValue('ks_spawn_ptm_kinases', {{ protbox_id: protboxId, uniprot: meta.uniprot, ptm_key: meta.ptmKey, ts: Date.now() }}, {{ priority: 'event' }});
                        }} catch (e) {{}}
                        cleanupMenu();
                    }});
                    menu.appendChild(showKinItem);
                }}
                menu.appendChild(removeItem);
                container.appendChild(menu);
                document.addEventListener('click', cleanupMenu);
            }};
            const bindPtmContextMenu = (svgElement, protboxId, meta) => {{
                if (!svgElement || !svgElement.node) return;
                svgElement.node.addEventListener('contextmenu', evt => showPtmContextMenu(evt, protboxId, meta));
            }};
            const isBackgroundTarget = (target) => {{
                if (!target) return false;
                if (target === draw.node) return true;
                if (target.getAttribute && target.getAttribute('data-kegg-bg') === '1') return true;
                const dtype = target.getAttribute ? target.getAttribute('data-type') : null;
                if (dtype && dtype.startsWith('group-')) return false;
                return false;
            }};
            Object.assign(tooltip.style, {{position: 'absolute', backgroundColor: 'rgba(0,0,0,0.8)', color: 'white',padding: '5px 10px', borderRadius: '4px', fontSize: '12px', pointerEvents: 'none',display: 'none', maxWidth: '300px', whiteSpace: 'normal', wordWrap: 'break-word'}});
            if (tooltip.parentNode !== container) container.appendChild(tooltip);
            const tooltipShowDelayMs = 450;
            let tooltipShowTimer = null;
            let tooltipPending = null;
            const clearTooltipTimer = () => {{
                if (tooltipShowTimer) {{
                    window.clearTimeout(tooltipShowTimer);
                    tooltipShowTimer = null;
                }}
            }};
            const hideTooltipNow = () => {{
                clearTooltipTimer();
                tooltipPending = null;
                if (!tooltip) return;
                tooltip.style.display = 'none';
                clearTooltipContent();
            }};
            const hoverTooltipsAllowed = () => tooltipsEnabled && !suppressHoverTooltips;
            const sanitizeTooltipHtml = (rawHtml) => {{
                const raw = String(rawHtml || '');
                if (!raw) return '';
                const template = document.createElement('template');
                template.innerHTML = raw;
                const allowed = new Set(['STRONG', 'EM', 'I', 'B', 'U', 'BR', 'SPAN', 'DIV']);
                const walk = (node) => {{
                    const children = Array.from(node.childNodes || []);
                    for (const child of children) {{
                        if (child.nodeType === Node.ELEMENT_NODE) {{
                            const tag = String(child.tagName || '').toUpperCase();
                            if (!allowed.has(tag)) {{
                                const replacement = document.createTextNode(child.textContent || '');
                                child.replaceWith(replacement);
                                continue;
                            }}
                            const attrs = Array.from(child.attributes || []);
                            for (const attr of attrs) {{
                                const className = String(attr.value || '');
                                if (attr.name.toLowerCase() !== 'class' || !['ptm-site-annotation-card', 'ptm-site-annotation-pair'].includes(className)) child.removeAttribute(attr.name);
                            }}
                            walk(child);
                        }} else if (child.nodeType === Node.COMMENT_NODE) {{
                            child.remove();
                        }}
                    }}
                }};
                walk(template.content);
                return template.innerHTML;
            }};
            const sanitizeEditorHtml = (rawHtml) => {{
                const raw = String(rawHtml || '');
                if (!raw) return '';
                const template = document.createElement('template');
                template.innerHTML = raw;
                const allowed = new Set(['BR', 'B', 'STRONG', 'I', 'EM', 'U', 'SPAN', 'DIV', 'P', 'SUB', 'SUP']);
                const walk = (node) => {{
                    const children = Array.from(node.childNodes || []);
                    for (const child of children) {{
                        if (child.nodeType === Node.ELEMENT_NODE) {{
                            const tag = String(child.tagName || '').toUpperCase();
                            if (!allowed.has(tag)) {{
                                const replacement = document.createTextNode(child.textContent || '');
                                child.replaceWith(replacement);
                                continue;
                            }}
                            const attrs = Array.from(child.attributes || []);
                            for (const attr of attrs) {{
                                child.removeAttribute(attr.name);
                            }}
                            walk(child);
                        }} else if (child.nodeType === Node.COMMENT_NODE) {{
                            child.remove();
                        }}
                    }}
                }};
                walk(template.content);
                return template.innerHTML;
            }};
            const setTooltipContent = (content, useHtml = false) => {{
                if (!tooltip) return;
                if (!hoverTooltipsAllowed()) {{
                    hideTooltipNow();
                    return;
                }}
                if (useHtml) {{
                    tooltip.innerHTML = sanitizeTooltipHtml(content || '');
                    const pair = tooltip.querySelector('.ptm-site-annotation-pair');
                    if (pair) {{
                        Object.assign(pair.style, {{display: 'flex', gap: '5px', maxWidth: '280px', whiteSpace: 'normal'}});
                        pair.querySelectorAll('.ptm-site-annotation-card').forEach(card => Object.assign(card.style, {{width: '132px', maxWidth: '132px', whiteSpace: 'normal', overflowWrap: 'anywhere'}}));
                    }}
                }} else {{
                    tooltip.textContent = content || '';
                }}
                if (!content) {{
                    tooltip.innerHTML = '';
                }}
            }};
            const scheduleTooltipShow = (content, useHtml, evt) => {{
                if (!hoverTooltipsAllowed() || !content || !evt) {{
                    hideTooltipNow();
                    return false;
                }}
                const pos = toContainerPosition(evt);
                const hoverTarget = evt.currentTarget || evt.target || null;
                tooltipPending = {{
                    content,
                    useHtml: !!useHtml,
                    left: pos.x + tooltipOffsetX,
                    top: pos.y + tooltipOffsetY,
                    clientX: evt.clientX,
                    clientY: evt.clientY,
                    target: hoverTarget,
                }};
                clearTooltipTimer();
                tooltipShowTimer = window.setTimeout(() => {{
                    tooltipShowTimer = null;
                    if (!hoverTooltipsAllowed() || !tooltipPending || !tooltipPending.content) {{
                        tooltipPending = null;
                        return;
                    }}
                    const pending = tooltipPending;
                    const liveTarget = (typeof document.elementFromPoint === 'function' && Number.isFinite(pending.clientX) && Number.isFinite(pending.clientY))
                        ? document.elementFromPoint(pending.clientX, pending.clientY)
                        : null;
                    if (!liveTarget || isBackgroundTarget(liveTarget)) {{
                        tooltipPending = null;
                        return;
                    }}
                    if (pending.target && liveTarget && pending.target !== liveTarget && !pending.target.contains(liveTarget) && !liveTarget.contains(pending.target)) {{
                        tooltipPending = null;
                        return;
                    }}
                    setTooltipContent(pending.content, pending.useHtml);
                    tooltip.style.display = 'block';
                    tooltip.style.left = `${{pending.left}}px`;
                    tooltip.style.top = `${{pending.top}}px`;
                    if (tooltipPinMode) pinVisibleTooltip(pending.target);
                }}, tooltipShowDelayMs);
                return true;
            }};
            const moveTooltipFromEvent = (evt) => {{
                if (tooltipPending && evt) {{
                    const pos = toContainerPosition(evt);
                    tooltipPending.left = pos.x + tooltipOffsetX;
                    tooltipPending.top = pos.y + tooltipOffsetY;
                    tooltipPending.clientX = evt.clientX;
                    tooltipPending.clientY = evt.clientY;
                    tooltipPending.target = evt.currentTarget || evt.target || tooltipPending.target || null;
                }}
                if (!tooltip || tooltip.style.display !== 'block') return false;
                if (!hoverTooltipsAllowed()) {{
                    hideTooltipNow();
                    return false;
                }}
                const pos = toContainerPosition(evt);
                tooltip.style.left = `${{pos.x + tooltipOffsetX}}px`;
                tooltip.style.top = `${{pos.y + tooltipOffsetY}}px`;
                return true;
            }};
            const bindPtmTooltipHover = (element, ptm) => {{
                if (!element?.node) return;
                element.attr({{
                    'data-tooltip': ptm?.tooltip || '',
                    'data-tooltip-html': ptm?.tooltip_html || ''
                }});
                element.node.addEventListener('mouseenter', evt => {{
                    const htmlTip = element.attr('data-tooltip-html') || '';
                    const tip = htmlTip || element.attr('data-tooltip') || '';
                    if (hoverTooltipsAllowed() && tip) scheduleTooltipShow(tip, Boolean(htmlTip), evt);
                }});
                element.node.addEventListener('mousemove', evt => {{
                    if (hoverTooltipsAllowed()) moveTooltipFromEvent(evt);
                }});
                element.node.addEventListener('mouseleave', () => hideTooltipNow());
            }};
            const pinIndicator = container.closest('.pathway-viewer-card')?.querySelector('[data-mk-tooltip-pin-indicator]');
            let tooltipPinMode = false;
            const pinnedTooltips = new Map();
            const setPinIndicator = (visible) => {{
                if (!pinIndicator) return;
                pinIndicator.style.display = visible ? 'inline-flex' : 'none';
                pinIndicator.textContent = 'Tooltips pinned (' + pinnedTooltips.size + ') · Ctrl+Alt+T to unpin';
            }};
            setPinIndicator(false);
            const pinVisibleTooltip = (sourceTarget) => {{
                if (tooltip.style.display !== 'block' || !tooltip.textContent?.trim()) return;
                const key = sourceTarget?.getAttribute?.('data-id') ||
                    [tooltip.innerHTML, tooltip.style.left, tooltip.style.top].join('|');
                if (pinnedTooltips.has(key)) {{ hideTooltipNow(); return; }}
                const pinnedTooltip = tooltip.cloneNode(true);
                pinnedTooltip.removeAttribute('id');
                pinnedTooltip.className = 'mk-pinned-tooltip';
                pinnedTooltip.style.display = 'block';
                pinnedTooltip.style.pointerEvents = 'none';
                pinnedTooltip.style.zIndex = '2000';
                container.appendChild(pinnedTooltip);
                pinnedTooltips.set(key, pinnedTooltip);
                hideTooltipNow();
                setPinIndicator(true);
            }};
            const togglePinnedTooltip = () => {{
                if (tooltipPinMode) {{
                    pinnedTooltips.forEach(node => node.remove());
                    pinnedTooltips.clear();
                    tooltipPinMode = false;
                    setPinIndicator(false);
                    return;
                }}
                tooltipPinMode = true;
                pinVisibleTooltip(tooltipPending?.target || null);
                setPinIndicator(true);
            }};
            const tooltipPinKeyHandler = evt => {{
                if (!(evt.ctrlKey && evt.altKey && !evt.shiftKey && String(evt.key || '').toLowerCase() === 't')) return;
                const card = container.closest('.pathway-viewer-card');
                if (!card || !card.getClientRects().length) return;
                const target = evt.target;
                if (target?.isContentEditable || /^(INPUT|TEXTAREA|SELECT)$/.test(String(target?.tagName || ''))) return;
                if (!tooltipPinMode && !container.matches(':hover') && !container.contains(document.activeElement)) return;
                evt.preventDefault();
                togglePinnedTooltip();
            }};
            document.addEventListener('keydown', tooltipPinKeyHandler);
            container.__mkTooltipPinKeyHandler = tooltipPinKeyHandler;
            const clearTooltipContent = () => {{
                if (!tooltip) return;
                tooltip.innerHTML = '';
            }};
            const resolveTooltipFromPoint = (clientX, clientY) => {{
                const stack = document.elementsFromPoint ? document.elementsFromPoint(clientX, clientY) : [document.elementFromPoint(clientX, clientY)];
                for (const el of stack) {{
                    if (!el || !el.getAttribute) continue;
                    let node = el;
                    while (node && node !== draw.node) {{
                        if (!node.getAttribute) break;
                        const dtype = node.getAttribute('data-type') || '';
                        if (dtype.startsWith('group-')) break;
                        const htmlTip = node.getAttribute('data-tooltip-html');
                        const tip = htmlTip || node.getAttribute('data-tooltip');
                        if (tip) {{
                            return {{ tip, useHtml: !!htmlTip }};
                        }}
                        node = node.parentNode;
                    }}
                }}
                return null;
            }};
            const updateTooltipFromEvent = (evt) => {{
                if (!evt || (typeof evt.buttons === 'number' && evt.buttons > 0)) return false;
                if (!hoverTooltipsAllowed()) {{
                    hideTooltipNow();
                    return false;
                }}
                const point = evt && evt.touches && evt.touches[0] ? evt.touches[0] : evt;
                if (!point) return false;
                const info = resolveTooltipFromPoint(point.clientX, point.clientY);
                if (!info || !info.tip) {{
                    hideTooltipNow();
                    return false;
                }}
                if (tooltip.style.display === 'block') {{
                    return moveTooltipFromEvent(evt);
                }}
                return scheduleTooltipShow(info.tip, info.useHtml, evt);
            }};
            const elementGroups = {{}};
            const selectionMap = new Map();
            let primarySelectionKey = null;
            let activeGroupEditId = null;
            const groupMap = {{}};
            const groupVisuals = {{}};
            const groupBackgrounds = {{}};
            let groupMembership = {{}};
            let groupMembershipAll = {{}};
            let groupParents = {{}};
            let groupCounter = 0;
            let groupEditIndicator = null;
            const entryKey = (type, id) => `${{type || ''}}::${{id || ''}}`;
            const protboxGroups = (pid) => {{
                const norm = normalizeProtboxId(pid);
                return norm ? groupMembership[norm] : null;
            }};
            const protboxInAnyGroup = (pid) => {{
                const gs = protboxGroups(pid);
                return !!(gs && gs.size);
            }};
            const sharesGroup = (a, b) => {{
                const na = normalizeProtboxId(a);
                const nb = normalizeProtboxId(b);
                if (!na || !nb) return true;
                const gA = groupMembership[na];
                const gB = groupMembership[nb];
                if (!gA || !gA.size) return true;
                if (!gB || !gB.size) return false;
                for (const gid of gA) {{
                    if (gB.has(gid)) return true;
                }}
                return false;
            }};
            const groupsForEntry = (type, id) => {{
                const key = entryKey(type, id);
                return groupMembershipAll[key] || null;
            }};
            const resolveRootGroup = (groupId) => {{
                let current = `${{groupId}}`;
                const visited = new Set();
                while (current && groupParents[current] && groupParents[current].size) {{
                    if (visited.has(current)) break;
                    visited.add(current);
                    const parent = Array.from(groupParents[current])[0];
                    current = `${{parent}}`;
                }}
                return current;
            }};
            const isGroupDescendant = (gid, ancestorId) => {{
                const target = `${{ancestorId}}`;
                const stack = [`${{gid}}`];
                const visited = new Set();
                while (stack.length) {{
                    const cur = stack.pop();
                    if (!cur || visited.has(cur)) continue;
                    visited.add(cur);
                    if (cur === target) return true;
                    const parents = groupParents[cur];
                    if (parents && parents.size) {{
                        parents.forEach(p => stack.push(`${{p}}`));
                    }}
                }}
                return false;
            }};
            const allMembersForEntry = (type, id) => {{
                const gs = groupsForEntry(type, id);
                if (!gs || !gs.size) return [{{ type, id }}];
                const acc = new Set();
                gs.forEach(gid => {{
                    collectMembersForGroup(gid).forEach(m => acc.add(entryKey(m.type, m.id)));
                }});
                return Array.from(acc).map(key => {{
                    const [t, ...rest] = key.split('::');
                    return {{ type: t, id: rest.join('::') }};
                }});
            }};
            const groupBackgroundLayer = draw.group();
            const foregroundGroup = draw.group();
            const handleGroup = foregroundGroup.group().attr({{ 'data-export-exclude': '1' }});
            const shapeGroup = foregroundGroup.group(); // shapes sit beneath arrows/protboxes
            const arrowGroup = foregroundGroup.group();
            const protboxGroup = foregroundGroup.group();
            const groupOverlay = foregroundGroup.group();
            const figureKeyGroup = foregroundGroup.group();
            const compoundGroup = draw.group();  
            const badgeLayer = draw.group().attr({{ 'data-type': 'multi-protein-layer' }});
            // Legend cards sit above everything else in the pathway, badges included.
            // It shares the foreground's offset, so cards use the same coordinates as other legends.
            const legendCardLayer = draw.group().attr({{ 'data-type': 'legend-card-layer' }});
            container.__mkBadgeLayerObserver = new MutationObserver(() => {{
                const children = draw.node.children;
                const ordered = children[children.length - 2] === badgeLayer.node && children[children.length - 1] === legendCardLayer.node;
                if (!ordered && badgeLayer.node.parentNode === draw.node && legendCardLayer.node.parentNode === draw.node) {{
                    draw.node.appendChild(badgeLayer.node);
                    draw.node.appendChild(legendCardLayer.node);
                }}
            }});
            container.__mkBadgeLayerObserver.observe(draw.node, {{ childList: true }});
            const textGroup = foregroundGroup.group();     
            const alignmentGuideGroup = foregroundGroup.group().attr({{ 'data-export-exclude': '1' }});
            const clearArrowPlacementPreview = () => {{
                if (arrowPlacementPreviewLine) {{
                    arrowPlacementPreviewLine.hide();
                }}
            }};
            const ensureArrowPlacementOverlay = () => {{
                if (arrowPlacementOverlay) return;
                // Listen on the SVG itself. A fixed transparent rectangle only
                // covers the original viewBox and leaves dead zones after pan
                // or zoom, especially near newly placed protboxes.
                arrowPlacementOverlay = true;
                draw.node.addEventListener('mousemove', (evt) => {{
                    if (!arrowPlacementMode || !arrowPlacementStart) return;
                    const point = draw.point(evt.clientX, evt.clientY);
                    if (!point) return;
                    if (!arrowPlacementPreviewLine) {{
                        arrowPlacementPreviewLine = handleGroup.line(0, 0, 0, 0)
                            .stroke({{ color: '#0f172a', width: 1.25, dasharray: '5,4' }})
                            .attr({{ 'data-type': 'arrow-placement-preview', 'pointer-events': 'none' }})
                            .hide();
                    }}
                    arrowPlacementPreviewLine.plot(
                        Number(arrowPlacementStart.x || 0),
                        Number(arrowPlacementStart.y || 0),
                        Number(point.x || 0),
                        Number(point.y || 0),
                    );
                    arrowPlacementPreviewLine.show();
                    handleGroup.front();
                }});
                draw.node.addEventListener('mousedown', (evt) => {{
                    if (evt.button !== 0 || !arrowPlacementMode) return;
                    evt.preventDefault();
                    evt.stopImmediatePropagation();
                    const point = draw.point(evt.clientX, evt.clientY);
                    if (!point) return;
                    if (!arrowPlacementStart) {{
                        arrowPlacementStart = {{ x: Number(point.x || 0), y: Number(point.y || 0) }};
                        clearArrowPlacementPreview();
                        handleGroup.front();
                        return;
                    }}
                    const startX = Number(arrowPlacementStart.x || 0);
                    const startY = Number(arrowPlacementStart.y || 0);
                    const endX = Number(point.x || 0);
                    const endY = Number(point.y || 0);
                    if (Math.hypot(endX - startX, endY - startY) < 2) {{
                        return;
                    }}
                    createStandaloneArrow(arrowPlacementMode, startX, startY, endX, endY);
                    arrowPlacementStart = null;
                    clearArrowPlacementPreview();
                    handleGroup.front();
                }}, true);
            }};
            const setArrowPlacementMode = (type = null) => {{
                arrowPlacementMode = type ? String(type || 'arrow') : null;
                arrowPlacementStart = null;
                clearArrowPlacementPreview();
                ensureArrowPlacementOverlay();
                if (arrowPlacementMode) {{
                    handleGroup.front();
                }}
                syncCanvasCursor();
                emitArrowPlacementState();
                return !!arrowPlacementMode;
            }};
            const setSelectorVisibility = (selector, visible) => {{
                const nodes = draw.find(selector);
                for (let i = 0; i < nodes.length; i++) {{
                    if (visible) {{
                        nodes[i].show();
                    }} else {{
                        nodes[i].hide();
                    }}
                }}
            }};
            const syncViewerOverlayState = () => {{
                window.__mkViewerOverlayState[exportKey] = Object.assign({{}}, overlayState);
            }};
            const emitViewerOverlayState = () => {{
                try {{
                    document.dispatchEvent(new CustomEvent('mk-viewer-controls-ready', {{
                        detail: {{ key: exportKey, state: Object.assign({{}}, overlayState) }}
                    }}));
                }} catch (err) {{
                    console.log('viewer overlay state event failed', err);
                }}
            }};
            const applyViewerOverlayState = () => {{
                setSelectorVisibility('[data-kegg-bg="1"]', overlayState.background !== false);
                setSelectorVisibility('[data-type="prot-box"], [data-type="prot-label"], [data-type="ptm-overflow-indicator"]', overlayState.protboxes !== false);
                setSelectorVisibility('[data-type="multi-protein-layer"]', overlayState.multiProteins === true && overlayState.protboxes !== false);
                setSelectorVisibility('[data-type="ptm-shape"], [data-type="ptm-shape-segment"], [data-type="ptm-shape-outline"]', overlayState.ptms !== false);
                setSelectorVisibility('[data-type="ptm-label"], [data-type="ptm-internal-label"]', overlayState.ptms !== false && overlayState.ptmLabels !== false);
                setSelectorVisibility('[data-type="ptm-symbol"], [data-type="ptm-internal-symbol"]', overlayState.ptms !== false && overlayState.ptmSymbols !== false);
                recenterInternalPtmPairs();
                if (typeof container.__mkRefreshPtmOverflowIndicators === 'function') container.__mkRefreshPtmOverflowIndicators();
                if (overlayState.arrows === false) {{
                    arrowGroup.hide();
                }} else {{
                    arrowGroup.show();
                }}
                if (overlayState.compounds === false) {{
                    compoundGroup.hide();
                }} else {{
                    compoundGroup.show();
                }}
                setSelectorVisibility('[data-type="compound"] [data-type="compound-label"]', overlayState.compounds !== false && overlayState.compoundLabels !== false);
                if (overlayState.groups === false) {{
                    groupBackgroundLayer.hide();
                    groupOverlay.hide();
                }} else {{
                    groupBackgroundLayer.show();
                    groupOverlay.show();
                }}
                tooltipsEnabled = overlayState.tooltips !== false;
                if (!tooltipsEnabled && tooltip) {{
                    tooltip.style.display = 'none';
                    clearTooltipContent();
                }}
                syncViewerOverlayState();
                emitViewerOverlayState();
            }};
            window.__mkViewerControls = window.__mkViewerControls || {{}};
            let appearanceObserver = null;
            let activeAppearance = {{}};
            applyArrowAppearanceTrim = (arrowId) => {{
                const arrow = getArrowById(arrowId);
                const line = draw.find(`[data-id="${{arrowId}}"]`)[0];
                const head = draw.find(`[data-id="${{arrowId}}_head"]`)[0];
                if (!arrow || !line || !line.node) return;
                const fullPath = buildArrowPathString(arrow);
                line.attr('d', fullPath);
                let totalLength = 0;
                try {{ totalLength = line.node.getTotalLength(); }} catch (err) {{ return; }}
                if (!Number.isFinite(totalLength) || totalLength <= 0) return;
                const backTrim = Math.max(0, Number(activeAppearance.edge_back_trim) || 0);
                const frontTrim = Math.max(0, Number(activeAppearance.edge_front_trim) || 0);
                const startLength = Math.min(totalLength, backTrim);
                const endLength = Math.max(startLength, totalLength - frontTrim);
                const tipLength = Math.max(0, totalLength - frontTrim);
                const tip = frontTrim > 0 ? line.node.getPointAtLength(tipLength) : {{ x: Number(arrow.x2 || 0), y: Number(arrow.y2 || 0) }};
                const tangentPoint = frontTrim > 0
                    ? line.node.getPointAtLength(Math.max(0, tipLength - Math.min(2, tipLength)))
                    : {{ x: Number(arrow.x2 || 0) - Math.cos(getArrowTangentAngle(arrow, false)), y: Number(arrow.y2 || 0) - Math.sin(getArrowTangentAngle(arrow, false)) }};
                let visiblePath = '';
                if (endLength - startLength <= 0.1) {{
                    visiblePath = '';
                }} else if (startLength <= 0.01 && endLength >= totalLength - 0.01) {{
                    visiblePath = fullPath;
                }} else {{
                    const span = endLength - startLength;
                    const steps = Math.min(1200, Math.max(1, Math.ceil(span / 1.5)));
                    let path = '';
                    for (let idx = 0; idx <= steps; idx += 1) {{
                        const point = line.node.getPointAtLength(startLength + (span * idx / steps));
                        path += (idx === 0 ? 'M ' : ' L ') + Number(point.x).toFixed(3) + ' ' + Number(point.y).toFixed(3);
                    }}
                    visiblePath = path;
                }}
                line.attr('d', visiblePath);
                const hit = draw.find(`[data-id="${{arrowId}}_hit"]`)[0];
                if (hit) hit.attr('d', visiblePath);
                const group = arrowHandleGroups[arrowId] || {{}};
                if (group.headHitbox) group.headHitbox.cx(Number(tip.x)).cy(Number(tip.y));
                if (!head) return;
                const angle = Math.atan2(Number(tip.y) - Number(tangentPoint.y), Number(tip.x) - Number(tangentPoint.x));
                const baseType = getArrowBaseType(arrow);
                if (baseType === 'arrow' && typeof head.plot === 'function') {{
                    const decor = getArrowDecorPoints(Number(tip.x), Number(tip.y), angle, 5);
                    head.plot([[decor.tip.x, decor.tip.y], [decor.left.x, decor.left.y], [decor.right.x, decor.right.y]]);
                }} else if (baseType === 'inhibition' && typeof head.plot === 'function') {{
                    const barAngle = getArrowInhibitorBarAngle(arrow, angle);
                    const bar = getArrowInhibitorBar(Number(tip.x), Number(tip.y), barAngle, 5);
                    head.plot(bar.left.x, bar.left.y, bar.right.x, bar.right.y);
                }} else if (SHAPED_ARROW_HEAD_TYPES.has(baseType)) {{
                    updateShapedArrowHead(head, baseType, Number(tip.x), Number(tip.y), angle);
                }}
            }};
            const setAppearanceScaleTransform = (el, scale, centerX, centerY) => {{
                if (!el || !el.dataset) return;
                const originalKey = 'mkAppearanceOriginaltransform';
                if (!(originalKey in el.dataset)) el.dataset[originalKey] = el.getAttribute('transform') || '';
                const originXKey = 'mkAppearanceScaleOriginX';
                const originYKey = 'mkAppearanceScaleOriginY';
                if (!(originXKey in el.dataset)) el.dataset[originXKey] = String(centerX);
                if (!(originYKey in el.dataset)) el.dataset[originYKey] = String(centerY);
                if (!('mkAppearanceMoveX' in el.dataset)) el.dataset.mkAppearanceMoveX = '0';
                if (!('mkAppearanceMoveY' in el.dataset)) el.dataset.mkAppearanceMoveY = '0';
                const originX = Number(el.dataset[originXKey]);
                const originY = Number(el.dataset[originYKey]);
                const moveX = Number(el.dataset.mkAppearanceMoveX) || 0;
                const moveY = Number(el.dataset.mkAppearanceMoveY) || 0;
                const originalTransform = String(el.dataset[originalKey] || '').trim();
                // Combine the size and drag offset into one affine matrix.
                // A separate translate() in a transform list can be scaled
                // depending on transform order, causing comparison slices to
                // drift away from the PTM body while its protbox is dragged.
                const translateX = originX * (1 - scale) + moveX;
                const translateY = originY * (1 - scale) + moveY;
                const needsMatrix = scale !== 1 || Math.abs(moveX) + Math.abs(moveY) > 0.001;
                const scaleAndMove = needsMatrix
                    ? `matrix(${{scale}} 0 0 ${{scale}} ${{translateX}} ${{translateY}})`
                    : '';
                const nextTransform = [originalTransform, scaleAndMove].filter(Boolean).join(' ');
                if (nextTransform) el.setAttribute('transform', nextTransform);
                else el.removeAttribute('transform');
            }};
            const moveAppearanceScaledElement = (el, deltaX, deltaY, scale, centerX, centerY) => {{
                if (!el || !el.dataset) return false;
                const hasAppearanceState = 'mkAppearanceOriginaltransform' in el.dataset ||
                    'mkAppearanceScaleOriginX' in el.dataset || 'mkAppearanceMoveX' in el.dataset;
                if (!hasAppearanceState) return false;
                setAppearanceScaleTransform(el, scale, centerX, centerY);
                el.dataset.mkAppearanceMoveX = String((Number(el.dataset.mkAppearanceMoveX) || 0) + deltaX);
                el.dataset.mkAppearanceMoveY = String((Number(el.dataset.mkAppearanceMoveY) || 0) + deltaY);
                setAppearanceScaleTransform(el, scale, centerX, centerY);
                return true;
            }};
            const alignPtmsToSnapPoints = (protboxId, points) => {{
                const entries = elementGroups[protboxId] || [];
                const moves = new Map();
                for (const {{element}} of entries) {{
                    if (element.attr('data-type') !== 'ptm-shape') continue;
                    const point = points[String(element.attr('data-pos-key') || '').toUpperCase()];
                    if (!point) continue;
                    const center = getPtmShapeCenter(element);
                    const dx = point.x - center.x, dy = point.y - center.y;
                    if (Math.abs(dx) > 0.001 || Math.abs(dy) > 0.001) {{
                        moves.set(element.attr('data-id'), {{ center, dx, dy }});
                    }}
                }}
                if (!moves.size) return;
                const ptmScale = Number(activeAppearance.ptm_scale || 100) / 100;
                for (const entry of entries) {{
                    const {{element}} = entry;
                    const type = element.attr('data-type');
                    if (!type?.startsWith('ptm-')) continue;
                    const shapeId = element.attr('data-ptm-shape-id') ||
                        String(element.attr('data-id') || '').replace(/_(label|symbol)$/, '_shape');
                    const move = moves.get(shapeId);
                    if (!move) continue;
                    const {{center, dx, dy}} = move;
                    const isComparisonPiece = type === 'ptm-shape-segment' || type === 'ptm-shape-outline';
                    if (!isComparisonPiece || !moveAppearanceScaledElement(element, dx, dy, ptmScale, center.x, center.y)) {{
                        element.dmove(dx, dy);
                    }}
                    if (Number.isFinite(entry.jsonX)) entry.jsonX += dx;
                    if (Number.isFinite(entry.jsonY)) entry.jsonY += dy;
                }}
            }};
            const squarePtmLabelPadding = ['kegg', 'wikipathways'].includes(String(settings.pathway_source || '').toLowerCase()) ? 2 : 0;
            const ptmLabelDirections = {{N1:[0,-1],N2:[0,-1],N3:[0,-1],S1:[0,1],S2:[0,1],S3:[0,1],W1:[-1,0],W2:[-1,0],E1:[1,0],E2:[1,0]}};
            const applyPtmLabelDistance = (el) => {{
                const posKey = String(el.dataset.posKey || '').toUpperCase();
                const direction = ptmLabelDirections[posKey];
                const shapePadding = el.dataset.ptmShape === 'square' ? squarePtmLabelPadding : 0;
                const offset = shapePadding + Math.max(0, Number(activeAppearance.ptm_label_offset) || 0);
                if ((!direction || !offset) && el.dataset.mkAppearanceOriginalTransform === undefined) return;
                const originalTransform = (el.dataset.mkAppearanceOriginalTransform ??= el.getAttribute('transform') || '').trim();
                const nextTransform = direction && offset > 0
                    ? [originalTransform, `translate(${{direction[0] * offset}} ${{direction[1] * offset}})`].filter(Boolean).join(' ')
                    : originalTransform;
                if (nextTransform) el.setAttribute('transform', nextTransform); else el.removeAttribute('transform');
            }};
            const compoundSvgNs = 'http://www.w3.org/2000/svg';
            const wikiCompoundPolygons = {{
                hexagon: [[0,0.5],[0.215,0],[0.785,0],[1,0.5],[0.785,1],[0.215,1]],
                pentagon: [[0,0.19],[0.62,0],[1,0.5],[0.62,1],[0,0.81]],
            }};
            const wikiCompoundShapes = new Set(['oval', 'rectangle', 'roundedrectangle', 'hexagon', 'pentagon', 'none']);
            const setWikiCompoundGeometry = (node, shape, x, y, width, height) => {{
                const element = SVG.adopt(node);
                if (shape === 'oval') {{
                    element.attr({{cx:x, cy:y, rx:width / 2, ry:height / 2}});
                }} else if (wikiCompoundPolygons[shape]) {{
                    element.plot(wikiCompoundPolygons[shape].map(([px, py]) => [x + width * (px - 0.5), y + height * (py - 0.5)]));
                }} else {{
                    const radius = shape === 'roundedrectangle' ? Math.min(width / 2, height / 2, 15 * height / Number(node.dataset.baseHeight)) : 0;
                    element.attr({{x:x - width / 2, y:y - height / 2, width, height, rx:radius, ry:radius}});
                }}
            }};
            const setCompoundComparisonClip = (rect, x, y, width, height, index, count) => {{
                rect.setAttribute('x', String(x - width / 2 + width * index / count));
                rect.setAttribute('y', String(y - height / 2 - 2));
                rect.setAttribute('width', String(width / count + 0.2));
                rect.setAttribute('height', String(height + 4));
            }};
            const applyAppearanceToCanvas = () => {{
                const canvasNode = getScopedNodeById('svgCanvas');
                if (!canvasNode) return false;
                const remember = (el, attr) => {{
                    const key = `mkAppearanceOriginal${{attr.replace(/[^a-z]/gi, '')}}`;
                    if (!(key in el.dataset)) el.dataset[key] = el.getAttribute(attr) || '';
                    return el.dataset[key];
                }};
                const paint = (el, attr, value, enabled) => {{
                    const original = remember(el, attr);
                    el.setAttribute(attr, enabled && value ? value : original);
                }};
                const setScaled = (el, attr, value) => {{
                    const original = Number(remember(el, attr));
                    const scale = Number(value) / 100;
                    if (!Number.isFinite(original) || !Number.isFinite(scale)) return;
                    if (attr === 'width' || attr === 'height') {{
                        const positionAttr = attr === 'width' ? 'x' : 'y';
                        const currentPosition = Number(el.getAttribute(positionAttr));
                        const currentSize = Number(el.getAttribute(attr));
                        const position = Number.isFinite(currentPosition) ? currentPosition : Number(remember(el, positionAttr));
                        const size = Number.isFinite(currentSize) ? currentSize : original;
                        if (Number.isFinite(position) && Number.isFinite(size)) {{
                            // Scale around the current center, not the initial
                            // saved coordinates. Appearance updates (including
                            // edge-only changes) must preserve user-moved nodes.
                            const currentCenter = position + size / 2;
                            el.setAttribute(positionAttr, String(currentCenter - (original * scale) / 2));
                        }}
                    }}
                    el.setAttribute(attr, String(original * scale));
                }};
                const style = activeAppearance || {{}};
                // Label and icon stroke from the More popup: drawn behind the text; size 0 restores the original.
                // kind: protein_text, ptm_text, metabolite_text or ptm_symbol.
                const strokeLabel = (el, kind) => {{
                    // Missing settings use the current defaults (mk_appearance_settings.APPEARANCE_STROKE_DEFAULTS).
                    const strokeDefaults = {STROKE_DEFAULTS_JSON};
                    const pick = (key, fallback) => style[key] ?? strokeDefaults[key] ?? fallback;
                    const width = Number(pick(`${{kind}}_stroke_width`, 0));
                    const on = Number.isFinite(width) && width > 0;
                    const rawOpacity = Number(pick(`${{kind}}_stroke_opacity`, 100));
                    const opacity = (Number.isFinite(rawOpacity) ? rawOpacity : 100) / 100;
                    const color = pick(`${{kind}}_stroke`, '#FFFFFF');
                    if (String(el.localName || '').toLowerCase() === 'image') {{
                        paint(el, 'filter', on ? iconHaloFilter(el, width, opacity, color) : '', on);
                        return;
                    }}
                    paint(el, 'stroke', color, on);
                    paint(el, 'stroke-width', String(width), on);
                    paint(el, 'stroke-opacity', String(opacity), on);
                    paint(el, 'stroke-linejoin', 'round', on);
                    paint(el, 'paint-order', 'stroke fill', on);
                }};
                // Image icons (SVG arrows, crosses, plus signs) cannot take a stroke, so a filter grows the icon's
                // shape by half the stroke size and paints it behind in the stroke color, like a text stroke.
                // One filter per drawing, kept in its <defs> so exports carry it.
                const iconHaloFilter = (el, width, opacity, color) => {{
                    const svg = el.ownerSVGElement;
                    if (!svg) return '';
                    const NS = 'http://www.w3.org/2000/svg';
                    let filter = svg.querySelector('filter[data-mk-icon-halo]');
                    if (!filter) {{
                        let defs = svg.querySelector(':scope > defs');
                        if (!defs) {{ defs = document.createElementNS(NS, 'defs'); svg.insertBefore(defs, svg.firstChild); }}
                        filter = document.createElementNS(NS, 'filter');
                        filter.setAttribute('id', 'mk-icon-halo-' + Math.random().toString(36).slice(2, 10));
                        filter.setAttribute('data-mk-icon-halo', '');
                        [['x', '-50%'], ['y', '-50%'], ['width', '200%'], ['height', '200%'], ['color-interpolation-filters', 'sRGB']].forEach(([k, v]) => filter.setAttribute(k, v));
                        filter.innerHTML = '<feMorphology in="SourceAlpha" operator="dilate" result="grown"/><feFlood/><feComposite in2="grown" operator="in" result="halo"/>'
                            + '<feMerge><feMergeNode in="halo"/><feMergeNode in="SourceGraphic"/></feMerge>';
                        defs.appendChild(filter);
                    }}
                    filter.querySelector('feMorphology').setAttribute('radius', String(width / 2));
                    filter.querySelector('feFlood').setAttribute('flood-color', color);
                    filter.querySelector('feFlood').setAttribute('flood-opacity', String(opacity));
                    return `url(#${{filter.id}})`;
                }};
                canvasNode.querySelectorAll('[data-type="prot-box"]').forEach((el) => {{
                    const proteinScale = Number(style.protein_scale || 100);
                    const previousWidth = Number(el.getAttribute('width'));
                    const previousHeight = Number(el.getAttribute('height'));
                    setScaled(el, 'width', style.protein_scale || 100);
                    setScaled(el, 'height', style.protein_scale || 100);
                    const id = el.getAttribute('data-id');
                    if (elementGroups[id]) {{
                        const x = Number(el.getAttribute('x')), y = Number(el.getAttribute('y'));
                        const width = Number(el.getAttribute('width')), height = Number(el.getAttribute('height'));
                        protboxMap[id] = {{ x, y, width, height }};
                        const points = updateProtboxSnapPoints(id, x, y, width, height);
                        if (proteinScale !== 100 || width !== previousWidth || height !== previousHeight) {{
                            alignPtmsToSnapPoints(id, points);
                        }}
                    }}
                    paint(el, 'fill', style.protein_fill, style.protein_fill_enabled === true);
                    paint(el, 'stroke', style.protein_outline, style.protein_outline_enabled === true);
                    if (style.protein_opacity !== undefined) el.setAttribute('opacity', String(Number(style.protein_opacity) / 100));
                    if (style.protein_outline_width !== undefined) el.setAttribute('stroke-width', style.protein_outline_width);
                }});
                canvasNode.querySelectorAll('[data-type="prot-box-segment"]').forEach((el) => {{
                    paint(el, 'fill', style.protein_fill, style.protein_fill_enabled === true);
                    if (style.protein_opacity !== undefined) el.setAttribute('opacity', String(Number(style.protein_opacity) / 100));
                    const scale = Number(style.protein_scale || 100) / 100;
                    const protboxId = String(el.getAttribute('data-protbox-id') || '');
                    const base = Array.from(canvasNode.querySelectorAll('[data-type="prot-box"]')).find((item) => item.getAttribute('data-id') === protboxId);
                    if (base && Number.isFinite(scale)) {{
                        const centerX = Number(base.getAttribute('x')) + Number(base.getAttribute('width')) / 2;
                        const centerY = Number(base.getAttribute('y')) + Number(base.getAttribute('height')) / 2;
                        setAppearanceScaleTransform(el, scale, centerX, centerY);
                    }}
                }});
                canvasNode.querySelectorAll('[data-type="prot-box-outline"]').forEach((el) => {{
                    paint(el, 'stroke', style.protein_outline, style.protein_outline_enabled === true);
                    if (style.protein_outline_width !== undefined) el.setAttribute('stroke-width', style.protein_outline_width);
                    if (style.protein_opacity !== undefined) el.setAttribute('opacity', String(Number(style.protein_opacity) / 100));
                }});
                canvasNode.querySelectorAll('[data-type="prot-label"]').forEach((el) => {{
                    if (style.protein_label_size) el.setAttribute('font-size', style.protein_label_size);
                    if (style.protein_label_font) el.setAttribute('font-family', style.protein_label_font);
                    paint(el, 'fill', style.protein_text, style.protein_text_enabled === true);
                    strokeLabel(el, 'protein_text');
                    if (style.protein_opacity !== undefined) el.setAttribute('opacity', String(Number(style.protein_opacity) / 100));
                }});
                canvasNode.querySelectorAll('[data-type="ptm-shape"], [data-type="ptm-shape-segment"], [data-type="ptm-shape-outline"]').forEach((el) => {{
                    const scale = Number(style.ptm_scale || 100) / 100;
                    const isRelatedSegment = el.getAttribute('data-type') === 'ptm-shape-segment' || el.getAttribute('data-type') === 'ptm-shape-outline';
                    if (isRelatedSegment) {{
                        const shapeId = String(el.getAttribute('data-ptm-shape-id') || '');
                        const shape = Array.from(canvasNode.querySelectorAll('[data-id]')).find((item) => item.getAttribute('data-id') === shapeId);
                        if (shape && Number.isFinite(scale)) {{
                            const readShapeNumber = (name) => {{
                                const raw = shape.getAttribute(name);
                                return raw === null || raw.trim() === '' ? NaN : Number(raw);
                            }};
                            // The hit shape may be a rect (pill) or a circle.
                            // Missing cx/cy must not coerce to zero; use its
                            // actual SVG bounding box to find the PTM anchor.
                            let centerX = readShapeNumber('cx');
                            let centerY = readShapeNumber('cy');
                            if (!Number.isFinite(centerX) || !Number.isFinite(centerY)) {{
                                let bounds = null;
                                try {{ bounds = shape.getBBox(); }} catch (bboxErr) {{}}
                                if (bounds) {{
                                    if (!Number.isFinite(centerX)) centerX = bounds.x + bounds.width / 2;
                                    if (!Number.isFinite(centerY)) centerY = bounds.y + bounds.height / 2;
                                }}
                            }}
                            if (!Number.isFinite(centerX)) centerX = readShapeNumber('x') + readShapeNumber('width') / 2;
                            if (!Number.isFinite(centerY)) centerY = readShapeNumber('y') + readShapeNumber('height') / 2;
                            if (!Number.isFinite(centerX) || !Number.isFinite(centerY)) return;
                            setAppearanceScaleTransform(el, scale, centerX, centerY);
                        }}
                    }} else {{
                        if (el.hasAttribute('r')) setScaled(el, 'r', style.ptm_scale || 100);
                        else if (el.hasAttribute('points')) {{
                            const original = String(remember(el, 'points') || '');
                            const coordinates = original.trim().split(/[\\s,]+/).map(Number);
                            if (coordinates.length >= 6 && coordinates.length % 2 === 0 && coordinates.every(Number.isFinite) && Number.isFinite(scale)) {{
                                const xs = coordinates.filter((_, index) => index % 2 === 0);
                                const ys = coordinates.filter((_, index) => index % 2 === 1);
                                const originalX = (Math.min(...xs) + Math.max(...xs)) / 2;
                                const originalY = (Math.min(...ys) + Math.max(...ys)) / 2;
                                const bounds = el.getBBox();
                                const centerX = bounds.x + bounds.width / 2;
                                const centerY = bounds.y + bounds.height / 2;
                                const scaled = coordinates.map((value, index) =>
                                    (index % 2 === 0 ? centerX + (value - originalX) * scale : centerY + (value - originalY) * scale));
                                const scaledPairs = [];
                                for (let index = 0; index < scaled.length; index += 2) scaledPairs.push([scaled[index], scaled[index + 1]]);
                                const polygon = SVG.adopt(el);
                                if (polygon && typeof polygon.plot === 'function') polygon.plot(scaledPairs);
                            }}
                        }} else {{
                            if (el.hasAttribute('width')) setScaled(el, 'width', style.ptm_scale || 100);
                            if (el.hasAttribute('height')) setScaled(el, 'height', style.ptm_scale || 100);
                            if (el.hasAttribute('rx')) setScaled(el, 'rx', style.ptm_scale || 100);
                            if (el.hasAttribute('ry')) setScaled(el, 'ry', style.ptm_scale || 100);
                        }}
                    }}
                    if (!String(el.dataset.type || '').includes('outline')) paint(el, 'fill', style.ptm_fill, style.ptm_fill_enabled === true);
                    paint(el, 'stroke', style.ptm_outline, style.ptm_outline_enabled === true);
                    if (style.ptm_opacity !== undefined) el.setAttribute('opacity', String(Number(style.ptm_opacity) / 100));
                    if (style.ptm_outline_width !== undefined) el.setAttribute('stroke-width', style.ptm_outline_width);
                }});
                canvasNode.querySelectorAll('[data-type="ptm-label"], [data-type="ptm-internal-label"]').forEach((el) => {{
                    if (style.ptm_label_size) el.setAttribute('font-size', style.ptm_label_size);
                    if (style.ptm_label_font) el.setAttribute('font-family', style.ptm_label_font);
                    paint(el, 'fill', style.ptm_text, style.ptm_text_enabled === true);
                    strokeLabel(el, 'ptm_text');
                    if (style.ptm_opacity !== undefined) el.setAttribute('opacity', String(Number(style.ptm_opacity) / 100));
                    applyPtmLabelDistance(el);
                }});
                canvasNode.querySelectorAll('[data-type="ptm-symbol"], [data-type="ptm-internal-symbol"]').forEach((el) => {{
                    if (style.ptm_symbol_size) {{
                        const requestedSize = Number(style.ptm_symbol_size);
                        if (Number.isFinite(requestedSize) && requestedSize > 0 && String(el.localName || '').toLowerCase() === 'image') {{
                            const x = Number(el.getAttribute('x'));
                            const y = Number(el.getAttribute('y'));
                            const width = Number(el.getAttribute('width'));
                            const height = Number(el.getAttribute('height'));
                            if ([x, y, width, height].every(Number.isFinite)) {{
                                const centerX = x + width / 2;
                                const centerY = y + height / 2;
                                el.setAttribute('x', String(centerX - requestedSize / 2));
                                el.setAttribute('y', String(centerY - requestedSize / 2));
                                el.setAttribute('width', String(requestedSize));
                                el.setAttribute('height', String(requestedSize));
                            }}
                        }} else {{
                            el.setAttribute('font-size', String(requestedSize));
                        }}
                    }}
                    if (style.ptm_label_font) el.setAttribute('font-family', style.ptm_label_font);
                    paint(el, 'fill', style.ptm_text, style.ptm_text_enabled === true);
                    strokeLabel(el, 'ptm_symbol');
                    if (style.ptm_opacity !== undefined) el.setAttribute('opacity', String(Number(style.ptm_opacity) / 100));
                }});
                recenterInternalPtmPairs();
                canvasNode.querySelectorAll('[data-type="compound"] [data-role="compound-shape"]').forEach((el) => {{
                    const wikiShape = el.dataset.wikiCompoundShape;
                    if (wikiShape && style.metabolite_scale) {{
                        const scale = Number(style.metabolite_scale) / 100;
                        const width = Number(el.dataset.baseWidth) * scale;
                        const height = Number(el.dataset.baseHeight) * scale;
                        const {{x, y}} = wikiShape === 'oval'
                            ? {{x:Number(el.getAttribute('cx')), y:Number(el.getAttribute('cy'))}}
                            : getPtmShapeCenter(SVG.adopt(el));
                        setWikiCompoundGeometry(el, wikiShape, x, y, width, height);
                        const compound = el.parentElement;
                        const slices = compound.querySelectorAll('[data-role="compound-comparison-clip"]');
                        compound.querySelectorAll('[data-role="compound-segment"]').forEach((segment, index) => {{
                            setWikiCompoundGeometry(segment, wikiShape, x, y, width, height);
                            setCompoundComparisonClip(slices[index], x, y, width, height, index, slices.length);
                        }});
                    }} else if (style.metabolite_scale) {{
                        const scale = Number(style.metabolite_scale) / 100;
                        const originalRadius = Number(remember(el, 'r'));
                        const centerX = Number(el.getAttribute('cx'));
                        const centerY = Number(el.getAttribute('cy'));
                        if (Number.isFinite(originalRadius) && Number.isFinite(scale) && scale > 0) {{
                            const radius = originalRadius * scale;
                            el.setAttribute('r', String(radius));
                            const compound = el.parentElement;
                            const segments = Array.from(compound.querySelectorAll('[data-role="compound-segment"]'));
                            const clipRects = Array.from(compound.querySelectorAll('[data-role="compound-comparison-clip"]'));
                            segments.forEach((segment, index) => {{
                                segment.setAttribute('r', String(radius));
                                const clipRect = clipRects[index];
                                if (!clipRect || !Number.isFinite(centerX) || !Number.isFinite(centerY)) return;
                                setCompoundComparisonClip(clipRect, centerX, centerY, 2 * radius, 2 * radius, index, segments.length);
                            }});
                            const label = compound.querySelector('[data-type="compound-label"]');
                            if (label) {{
                                const originalY = Number(remember(label, 'y'));
                                if (Number.isFinite(originalY)) label.setAttribute('y', String(originalY + radius - originalRadius));
                            }}
                        }}
                    }}
                    paint(el, 'fill', style.metabolite_fill, style.metabolite_fill_enabled === true);
                    paint(el, 'stroke', style.metabolite_outline, style.metabolite_outline_enabled === true);
                    if (style.metabolite_opacity !== undefined) el.setAttribute('opacity', String(Number(style.metabolite_opacity) / 100));
                    if (style.metabolite_outline_width !== undefined) el.setAttribute('stroke-width', style.metabolite_outline_width);
                }});
                canvasNode.querySelectorAll('[data-role="compound-segment"]').forEach((el) => {{
                    paint(el, 'fill', style.metabolite_fill, style.metabolite_fill_enabled === true);
                    paint(el, 'stroke', style.metabolite_outline, style.metabolite_outline_enabled === true);
                    if (style.metabolite_opacity !== undefined) el.setAttribute('opacity', String(Number(style.metabolite_opacity) / 100));
                    if (style.metabolite_outline_width !== undefined) el.setAttribute('stroke-width', style.metabolite_outline_width);
                }});
                canvasNode.querySelectorAll('[data-type="compound-label"]').forEach((el) => {{
                    if (style.metabolite_label_size) el.setAttribute('font-size', style.metabolite_label_size);
                    if (style.metabolite_label_font) el.setAttribute('font-family', style.metabolite_label_font);
                    paint(el, 'fill', style.metabolite_text, style.metabolite_text_enabled === true);
                    strokeLabel(el, 'metabolite_text');
                    if (style.metabolite_opacity !== undefined) el.setAttribute('opacity', String(Number(style.metabolite_opacity) / 100));
                }});
                canvasNode.querySelectorAll('[data-type="arrow"], [data-type="arrow"] path, [data-type="arrow"] line, [data-type="arrow"] polygon, [data-type="arrow-head"], path[data-role="arrow-path"]').forEach((el) => {{
                    const isArrowGroup = el.getAttribute('data-type') === 'arrow';
                    if (el.getAttribute('data-type') === 'arrow-head' && !['circle', 'cleavage'].includes(el.getAttribute('data-head-shape'))) paint(el, 'fill', style.edge_color, style.edge_color_enabled === true);
                    else paint(el, 'stroke', style.edge_color, style.edge_color_enabled === true);
                    if (style.edge_width && !isArrowGroup) el.setAttribute('stroke-width', style.edge_width);
                    if ((isArrowGroup || el.getAttribute('data-type') === 'arrow-head') && style.edge_opacity !== undefined) el.setAttribute('opacity', String(Number(style.edge_opacity) / 100));
                }});
                Object.keys(protboxMap).forEach((protboxId) => updateHandleDists(protboxId));
                Object.keys(protboxMap).forEach((protboxId) => {{
                    if (!attachments[protboxId]) return;
                    Object.keys(attachments[protboxId]).forEach((side) => updateArrowPositions(protboxId, side));
                }});
                arrows.forEach((_arrow, index) => applyArrowAppearanceTrim(arrowIdFromIndex(index)));
                return true;
            }};
            const applyAppearance = (style = {{}}) => {{
                activeAppearance = Object.assign({{}}, style || {{}});
                if (!applyAppearanceToCanvas()) return false;
                if (appearanceObserver) appearanceObserver.disconnect();
                const canvasNode = getScopedNodeById('svgCanvas');
                if (canvasNode && typeof MutationObserver !== 'undefined') {{
                    appearanceObserver = new MutationObserver((records) => {{
                        // SVG.js .front() reorders existing children by
                        // removing and re-adding them. Those are not new
                        // appearance targets; reapplying for each reorder
                        // loops through arrow refreshes during a node drag.
                        const removedNodes = new Set();
                        records.forEach((record) => Array.from(record.removedNodes || []).forEach((node) => removedNodes.add(node)));
                        const addedNewContent = records.some((record) => Array.from(record.addedNodes || []).some((node) => !removedNodes.has(node)));
                        if (addedNewContent) applyAppearanceToCanvas();
                    }});
                    appearanceObserver.observe(canvasNode, {{ childList: true, subtree: true }});
                }}
                return true;
            }};
            const viewerControlApi = window.__mkViewerControls[exportKey] = {{
                applyAppearance,
                toggle: (key) => {{
                    if (!(key in overlayState)) return Object.assign({{}}, overlayState);
                    overlayState[key] = !(overlayState[key] !== false);
                    applyViewerOverlayState();
                    return Object.assign({{}}, overlayState);
                }},
                set: (key, value) => {{
                    if (!(key in overlayState)) return Object.assign({{}}, overlayState);
                    overlayState[key] = !!value;
                    applyViewerOverlayState();
                    return Object.assign({{}}, overlayState);
                }},
                getState: () => Object.assign({{}}, overlayState),
                getAppearance: () => Object.assign({{}}, activeAppearance),
                apply: () => {{
                    applyViewerOverlayState();
                    return Object.assign({{}}, overlayState);
                }}
            }};
            const savedAppearance = settings.appearance_overrides && settings.appearance_overrides[exportKey];
            if (savedAppearance && typeof savedAppearance === 'object') window.setTimeout(() => applyAppearance(savedAppearance), 0);
            let mouseMode = 'drag';
            const canDeleteSelection = () => {{
                if (resolveSelectedArrowActionId()) return true;
                if (!selectedType) return false;
                const hasSelectedId = !(selectedId === null || selectedId === undefined || String(selectedId).trim() === '');
                if (!hasSelectedId) return false;
                return new Set(['prot-box', 'group', 'arrow', 'arrow-hitbox', 'arrow-head', 'arrow-start', 'arrow-end', 'arrow-mid', 'compound', 'figure-key', 'text-box', 'ptm-shape', 'ptm-label', 'ptm-symbol']).has(selectedType);
            }};
            function resolveSelectedArrowActionId() {{
                const selectedProtIds = typeof getSelectedProtboxes === 'function' ? getSelectedProtboxes() : [];
                if (selectedType === 'arrow' || selectedType === 'arrow-hitbox') {{
                    return selectedId || null;
                }}
                if (selectedType === 'arrow-start' || selectedType === 'arrow-end' || selectedType === 'arrow-mid') {{
                    return (selectedId || '').replace(/_(start|end|mid)$/, '') || null;
                }}
                if (Array.isArray(selectedProtIds) && selectedProtIds.length === 2 && typeof findArrowBetweenProtboxes === 'function') {{
                    return findArrowBetweenProtboxes(selectedProtIds[0], selectedProtIds[1]) || null;
                }}
                return null;
            }}
            function getSelectionInteractionState() {{
                const selectedProtIds = typeof getSelectedProtboxes === 'function' ? getSelectedProtboxes() : [];
                const selectedArrowId = resolveSelectedArrowActionId();
                return {{
                    selectedProtboxCount: Array.isArray(selectedProtIds) ? selectedProtIds.length : 0,
                    selectedArrowId: selectedArrowId || '',
                    canAutoConnect: Array.isArray(selectedProtIds) && selectedProtIds.length >= 2,
                    canModifyInteractor: !!selectedArrowId,
                }};
            }}
            const emitSelectionState = () => {{
                const interactionState = getSelectionInteractionState();
                document.dispatchEvent(new CustomEvent('mk-viewer-selection-state', {{
                    detail: Object.assign({{ key: exportKey, canDelete: canDeleteSelection(), type: selectedType || '', id: selectedId || '' }}, interactionState)
                }}));
            }};
            const emitSnapState = () => {{
                document.dispatchEvent(new CustomEvent('mk-viewer-snap-state', {{
                    detail: {{
                        key: exportKey,
                        protboxSnap: !!protboxSnapEnabled,
                        protboxAlign: !!protboxAlignmentSnapEnabled,
                        arrowSnap: !!arrowSideSnapEnabled
                    }}
                }}));
            }};
            const emitMouseModeState = () => {{
                document.dispatchEvent(new CustomEvent('mk-viewer-mouse-mode', {{
                    detail: {{ key: exportKey, mode: mouseMode }}
                }}));
            }};
            const emitArrowPlacementState = () => {{
                document.dispatchEvent(new CustomEvent('mk-viewer-arrow-placement-state', {{
                    detail: {{
                        key: exportKey,
                        active: !!arrowPlacementMode,
                        type: arrowPlacementMode || ''
                    }}
                }}));
            }};
            const shouldUseSelectionBoxEvent = (evt) => {{
                const modifier = !!(evt && (evt.ctrlKey || evt.metaKey));
                return mouseMode === 'selection' ? !modifier : modifier;
            }};
            const shouldUseProtboxSnap = (protboxId = null) => {{
                const activeForThisProtbox = !!(activeDragProtboxId && (!protboxId || activeDragProtboxId === protboxId));
                const shiftOverride = !!(shiftKeyDown && activeForThisProtbox);
                return protboxSnapEnabled ? !shiftOverride : shiftOverride;
            }};
            const shouldUseProtboxAlignmentSnap = (protboxId = null) => {{
                const activeForThisProtbox = !!(activeDragProtboxId && (!protboxId || activeDragProtboxId === protboxId));
                const shiftOverride = !!(shiftKeyDown && activeForThisProtbox);
                return protboxAlignmentSnapEnabled ? !shiftOverride : shiftOverride;
            }};
            let selectionBoxActive = false;
            let selectionBoxRect = null;
            let selectionBoxStart = null;
            let selectionBoxEnd = null;
            let selectionBoxStartScreen = null;
            let selectionBoxEndScreen = null;
            let suppressNextBackgroundClick = false;
            let suppressHoverTooltips = false;
            let arrowPlacementMode = null;
            let arrowPlacementStart = null;
            let arrowPlacementOverlay = null;
            let arrowPlacementPreviewLine = null;
            let arrowClipboard = null;
            let arrowClipboardPasteCount = 0;
            const ARROW_CLIPBOARD_PASTE_OFFSET = 24;
            const normalizeBounds = (a, b) => {{
                if (!a || !b) return null;
                const left = Math.min(a.x, b.x);
                const right = Math.max(a.x, b.x);
                const top = Math.min(a.y, b.y);
                const bottom = Math.max(a.y, b.y);
                return {{ left, right, top, bottom }};
            }};
            const getScreenBounds = (el) => {{
                if (!el || !el.node || typeof el.node.getBoundingClientRect !== 'function') return null;
                const b = el.node.getBoundingClientRect();
                return normalizeBounds({{ x: b.left, y: b.top }}, {{ x: b.right, y: b.bottom }});
            }};
            const getSvgBounds = (el) => {{
                if (!el) return null;
                try {{
                    const b = el.rbox ? el.rbox(draw) : null;
                    if (b && typeof b.x === 'number') {{
                        return normalizeBounds({{ x: b.x, y: b.y }}, {{ x: b.x + b.width, y: b.y + b.height }});
                    }}
                }} catch (err) {{}}
                try {{
                    const b = el.bbox ? el.bbox() : null;
                    if (b && typeof b.x === 'number') {{
                        return normalizeBounds({{ x: b.x, y: b.y }}, {{ x: b.x + b.width, y: b.y + b.height }});
                    }}
                }} catch (err) {{}}
                return null;
            }};
            const syncCanvasCursor = () => {{
                const canvasEl = getCanvasEl();
                if (!canvasEl) return;
                if (arrowPlacementMode) {{
                    canvasEl.style.cursor = 'crosshair';
                    return;
                }}
                if (selectionBoxActive) {{
                    canvasEl.style.cursor = 'crosshair';
                    return;
                }}
                if (isPanning) {{
                    canvasEl.style.cursor = 'grab';
                    return;
                }}
                canvasEl.style.cursor = 'default';
            }};
            const findTextBlockByDomId = (id) => textBlocks.find(tb => tb && (tb._client_id === id || `text_${{tb.text_id}}` === id));
            const baseTextStyle = () => ({{
                fontFamily: settings?.textbox_label_font || 'Arial',
                fontSize: settings?.textbox_label_size || 14,
                color: '#000000',
                align: 'center',
                vertical: 'center',
                bold: false,
                italic: false,
                underline: false
            }});
            const resolveTextStyle = (textBlock) => {{
                const merged = Object.assign({{}}, baseTextStyle(), textBlock?.text_style || {{}});
                if (textBlock?.fgcolor) merged.color = textBlock.fgcolor;
                return merged;
            }};
            const applyStyleToEditor = (editor, style) => {{
                if (!editor || !style) return;
                editor.style.fontFamily = style.fontFamily || baseTextStyle().fontFamily;
                editor.style.fontSize = `${{style.fontSize || baseTextStyle().fontSize}}px`;
                editor.style.color = style.color || baseTextStyle().color;
                editor.style.textAlign = style.align || 'left';
                editor.style.fontWeight = style.bold ? 'bold' : 'normal';
                editor.style.fontStyle = style.italic ? 'italic' : 'normal';
                editor.style.textDecoration = style.underline ? 'underline' : 'none';
                editor.style.display = 'flex';
                editor.style.flexDirection = 'column';
                editor.style.width = '100%';
                editor.style.height = '100%';
                const vMap = {{ top: 'flex-start', center: 'center', bottom: 'flex-end' }};
                editor.style.justifyContent = vMap[style.vertical] || 'flex-start';
                const hMap = {{ left: 'flex-start', center: 'center', right: 'flex-end' }};
                editor.style.alignItems = hMap[style.align] || 'flex-start';
            }};
            const selectionInsideEditor = (editor) => {{
                const sel = window.getSelection();
                return !!(editor && sel && sel.rangeCount && editor.contains(sel.anchorNode));
            }};
            const ensureSelectionForMenu = (editor) => {{
                if (!editor) return;
                const sel = window.getSelection();
                if (!sel || sel.rangeCount === 0 || sel.isCollapsed || !editor.contains(sel.anchorNode)) {{
                    const range = document.createRange();
                    range.selectNodeContents(editor);
                    sel.removeAllRanges();
                    sel.addRange(range);
                }}
            }};
            const applyStyleToSelection = (editor, styleMap) => {{
                const sel = window.getSelection();
                if (!selectionInsideEditor(editor) || !sel || sel.isCollapsed) return false;
                const range = sel.getRangeAt(0);
                const span = document.createElement('span');
                Object.assign(span.style, styleMap || {{}});
                span.appendChild(range.extractContents());
                range.insertNode(span);
                sel.removeAllRanges();
                const newRange = document.createRange();
                newRange.selectNodeContents(span);
                sel.addRange(newRange);
                return true;
            }};
            const positionTextHandles = (id, textBlock) => {{
                const handles = textHandleGroups[id];
                if (!handles || !handles.handles) return;
                const tb = textBlock || findTextBlockByDomId(id);
                if (!tb) return;
                const {{ x = 0, y = 0, width = 60, height = 20 }} = tb;
                const dirs = Object.keys(handles.handles);
                dirs.forEach(dir => {{
                    const handle = handles.handles[dir];
                    if (!handle) return;
                    let hx = x, hy = y;
                    if (dir.includes('e')) hx = x + width;
                    if (dir.includes('s')) hy = y + height;
                    if (dir === 'n' || dir === 's') hx = x + width / 2;
                    if (dir === 'e' || dir === 'w') hy = y + height / 2;
                    handle.center(hx, hy);
                }});
            }};
            const removeTextHandles = (id) => {{
                const entry = textHandleGroups[id];
                if (!entry) return;
                Object.values(entry.handles || {{}}).forEach(h => {{
                    try {{ h.remove(); }} catch (err) {{}}
                }});
                delete textHandleGroups[id];
            }};
            function beginTextResize(evt, id, dir) {{
                const tb = findTextBlockByDomId(id);
                if (!tb) return;
                evt.preventDefault();
                evt.stopPropagation();
                if (isTextEditing && activeTextEditorId === id) {{
                    exitTextEditMode(true);
                }}
                const start = draw.point(evt.clientX, evt.clientY);
                const startGeom = {{ x: tb.x || 0, y: tb.y || 0, width: tb.width || 60, height: tb.height || 20 }};
                const minSize = 30;
                const onMove = (moveEvt) => {{
                    const pt = draw.point(moveEvt.clientX, moveEvt.clientY);
                    let dx = pt.x - start.x;
                    let dy = pt.y - start.y;
                    let {{ x, y, width, height }} = startGeom;
                    if (dir.includes('w')) {{ x = startGeom.x + dx; width = startGeom.width - dx; }}
                    if (dir.includes('n')) {{ y = startGeom.y + dy; height = startGeom.height - dy; }}
                    if (dir.includes('e')) {{ width = startGeom.width + dx; }}
                    if (dir.includes('s')) {{ height = startGeom.height + dy; }}
                    width = Math.max(minSize, width);
                    height = Math.max(minSize, height);
                    if (dir.includes('w')) {{ x = startGeom.x + (startGeom.width - width); }}
                    if (dir.includes('n')) {{ y = startGeom.y + (startGeom.height - height); }}
                    tb.x = x;
                    tb.y = y;
                    tb.width = width;
                    tb.height = height;
                    applyTextBoxLayout(id, tb);
                }};
                const onUp = () => {{
                    document.removeEventListener('mousemove', onMove);
                    document.removeEventListener('mouseup', onUp);
                    Shiny?.setInputValue('element_moved', {{ type: 'text-box', id, x: tb.x, y: tb.y, width: tb.width, height: tb.height }}, {{ priority: 'event' }});
                    persistTextBlockChange(tb, 'resize');
                }};
                document.addEventListener('mousemove', onMove);
                document.addEventListener('mouseup', onUp);
            }}
            const ensureTextHandles = (id, textBlock) => {{
                if (textHandleGroups[id]) {{
                    positionTextHandles(id, textBlock);
                    handleGroup.front();
                    Object.values(textHandleGroups[id].handles || {{}}).forEach(h => h.front());
                    return textHandleGroups[id];
                }}
                const getEditorFor = () => {{
                    const grp = draw.findOne(`[data-id="${{id}}"]`);
                    return grp ? grp.node.querySelector('.mk-text-editor') : null;
                }};
                const handleDirs = ['nw','n','ne','e','se','s','sw','w'];
                const handles = {{}};
                handleDirs.forEach(dir => {{
                    const h = handleGroup.rect(8, 8).center(textBlock?.x || 0, textBlock?.y || 0).addClass('text-resize-handle').attr({{ 'data-type': 'text-resize', 'data-handle': dir, 'data-owner': id }}).hide();
                    const cursorMap = {{ n: 'ns-resize', s: 'ns-resize', e: 'ew-resize', w: 'ew-resize', ne: 'nesw-resize', sw: 'nesw-resize', nw: 'nwse-resize', se: 'nwse-resize' }};
                    h.node.style.cursor = cursorMap[dir] || 'pointer';
                    h.on('mousedown', (evt) => beginTextResize(evt, id, dir));
                    h.node.addEventListener('contextmenu', (evt) => {{
                        evt.preventDefault();
                        evt.stopPropagation();
                        showTextBoxMenu(evt, id, getEditorFor());
                    }});
                    handles[dir] = h;
                }});
                textHandleGroups[id] = {{ handles }};
                handleGroup.front();
                Object.values(handles).forEach(h => h.front());
                positionTextHandles(id, textBlock);
                return textHandleGroups[id];
            }};
            const toggleTextHandles = (id, show = false) => {{
                const entry = textHandleGroups[id];
                if (!entry) return;
                Object.values(entry.handles || {{}}).forEach(h => {{
                    if (show) {{
                        h.show();
                        h.front();
                    }} else {{
                        h.hide();
                    }}
                }});
                if (show) handleGroup.front();
            }};
            const applyTextBoxLayout = (id, textBlock) => {{
                const group = draw.findOne(`[data-id="${{id}}"]`);
                if (!group) return;
                const rect = group.findOne('[data-role="text-rect"]');
                const fo = group.findOne('[data-role="text-fo"]');
                const hit = group.findOne('[data-role="text-hit"]');
                const outline = group.findOne('[data-role="text-outline"]');
                const w = textBlock.width || 60;
                const h = textBlock.height || 20;
                const x = textBlock.x || 0;
                const y = textBlock.y || 0;
                if (rect) rect.size(w, h).move(x, y);
                if (fo) fo.size(w, h).move(x, y);
                if (outline) outline.size(w, h).move(x, y);
                if (hit) hit.size(w + TEXT_HIT_PADDING * 2, h + TEXT_HIT_PADDING * 2).move(x - TEXT_HIT_PADDING, y - TEXT_HIT_PADDING);
                positionTextHandles(id, textBlock);
            }};
            const persistTextBlockChange = (tb, reason = 'edit') => {{
                if (!tb) return;
                const payload = {{
                    type: 'text-box',
                    id: tb._client_id,
                    text_id: tb.text_id,
                    x: tb.x,
                    y: tb.y,
                    width: tb.width,
                    height: tb.height,
                    label: tb.label,
                    html: tb.html,
                    text_style: tb.text_style,
                    bgcolor: tb.bgcolor,
                    fgcolor: tb.fgcolor,
                    border_color: tb.border_color,
                    reason,
                    timestamp: Date.now()
                }};
                Shiny?.setInputValue('text_box_changed', payload, {{ priority: 'event' }});
            }};
            const syncTextContentToBlock = (tb, editor) => {{
                if (!tb || !editor) return tb;
                tb.html = sanitizeEditorHtml(editor.innerHTML);
                tb.label = editor.textContent || '';
                tb.text_style = resolveTextStyle(tb);
                return tb;
            }};
            const enterTextEditMode = (id, opts = {{}}) => {{
                const group = draw.findOne(`[data-id="${{id}}"]`);
                if (!group) return;
                const editor = group.node.querySelector('.mk-text-editor');
                const tb = findTextBlockByDomId(id);
                if (!editor || !tb) return;
                if (activeTextEditorId && activeTextEditorId !== id) {{
                    exitTextEditMode(true);
                }}
                isTextEditing = true;
                activeTextEditorId = id;
                editor.contentEditable = true;
                editor.focus();
                const range = document.createRange();
                const sel = window.getSelection();
                if (opts.selectAll) {{
                    range.selectNodeContents(editor);
                }} else {{
                    range.selectNodeContents(editor);
                    range.collapse(false);
                }}
                sel.removeAllRanges();
                sel.addRange(range);
                applyStyleToEditor(editor, resolveTextStyle(tb));
            }};
            const exitTextEditMode = (save = true) => {{
                if (!activeTextEditorId) return;
                const group = draw.findOne(`[data-id="${{activeTextEditorId}}"]`);
                const tb = findTextBlockByDomId(activeTextEditorId);
                const editor = group?.node.querySelector('.mk-text-editor');
                if (editor) {{
                    if (save && tb) {{
                        syncTextContentToBlock(tb, editor);
                        persistTextBlockChange(tb, 'edit');
                    }}
                    editor.contentEditable = false;
                }}
                isTextEditing = false;
                activeTextEditorId = null;
            }};
            const showTextFormatMenu = (evt, id, editor) => {{
                evt.preventDefault();
                evt.stopPropagation();
                removeExistingContextMenu();
                if (!editor) return;
                const sel = window.getSelection();
                if (!selectionInsideEditor(editor) || !sel || sel.isCollapsed) return;
                const tb = findTextBlockByDomId(id);
                if (!tb) return;
                const style = resolveTextStyle(tb);
                const menu = document.createElement('div');
                menu.className = 'context-menu text-context-menu';
                menu.style.position = 'fixed';
                menu.style.left = `${{evt.clientX + menuOffsetX}}px`;
                menu.style.top = `${{evt.clientY + menuOffsetY}}px`;
                menu.style.backgroundColor = 'white';
                menu.style.border = '1px solid #ccc';
                menu.style.padding = '4px 6px';
                menu.style.fontSize = '12px';
                menu.style.zIndex = '1200';
                menu.style.minWidth = '180px';
                const applyAndPersist = (styleMap, patch = null) => {{
                    if (!applyStyleToSelection(editor, styleMap || {{}})) {{
                        tb.text_style = Object.assign(resolveTextStyle(tb), patch || styleMap || {{}});
                        applyStyleToEditor(editor, tb.text_style);
                    }}
                    if ((patch && patch.color) || (styleMap && styleMap.color)) {{
                        tb.fgcolor = patch?.color || styleMap?.color;
                    }}
                    syncTextContentToBlock(tb, editor);
                    persistTextBlockChange(tb, 'format');
                }};
                const ul = document.createElement('ul');
                ul.style.listStyle = 'none';
                ul.style.margin = '0';
                ul.style.padding = '0';
                const makeSubmenu = (parentLi) => {{
                    const sub = document.createElement('div');
                    sub.className = 'context-submenu';
                    sub.style.position = 'absolute';
                    sub.style.left = '100%';
                    sub.style.top = '0';
                    sub.style.backgroundColor = 'white';
                    sub.style.border = '1px solid #ccc';
                    sub.style.padding = '6px';
                    sub.style.margin = '0';
                    sub.style.display = 'none';
                    sub.style.minWidth = '180px';
                    sub.style.boxShadow = '0 2px 6px rgba(0,0,0,0.15)';
                    parentLi.style.position = 'relative';
                    parentLi.addEventListener('mouseenter', () => sub.style.display = 'block');
                    parentLi.addEventListener('mouseleave', () => sub.style.display = 'none');
                    parentLi.appendChild(sub);
                    return sub;
                }};
                // Font submenu with regex search
                const liFont = document.createElement('li');
                liFont.textContent = 'Font';
                liFont.style.padding = '4px 8px';
                liFont.style.cursor = 'pointer';
                const fontSub = makeSubmenu(liFont);
                const fontSearch = document.createElement('input');
                fontSearch.type = 'text';
                fontSearch.placeholder = 'Search fonts (regex)';
                fontSearch.style.width = '100%';
                fontSearch.style.boxSizing = 'border-box';
                fontSearch.style.marginBottom = '6px';
                fontSearch.addEventListener('click', (e) => {{
                    e.stopPropagation();
                }});
                fontSub.appendChild(fontSearch);
                const fontList = document.createElement('ul');
                fontList.style.listStyle = 'none';
                fontList.style.margin = '0';
                fontList.style.padding = '0';
                fontList.style.maxHeight = '200px';
                fontList.style.overflowY = 'auto';
                fontSub.appendChild(fontList);
                const fonts = ['Arial','Calibri','Helvetica','Georgia','Times New Roman','Courier New','Verdana','Tahoma','Trebuchet MS','Garamond','Palatino','Comic Sans MS'];
                const renderFonts = () => {{
                    fontList.innerHTML = '';
                    let regex = null;
                    try {{
                        const val = fontSearch.value.trim();
                        regex = val ? new RegExp(val, 'i') : null;
                    }} catch (err) {{ regex = null; }}
                    fonts.forEach(f => {{
                        if (regex && !regex.test(f)) return;
                        const item = document.createElement('li');
                        item.textContent = f;
                        item.style.padding = '4px 6px';
                        item.style.cursor = 'pointer';
                        item.style.fontFamily = f;
                        item.addEventListener('mousedown', (e) => e.stopPropagation());
                        item.addEventListener('click', (e) => {{
                            e.stopPropagation();
                            applyAndPersist({{ fontFamily: f }}, {{ fontFamily: f }});
                            fontSub.style.display = 'none';
                            menu.remove();
                        }});
                        fontList.appendChild(item);
                    }});
                }};
                fontSearch.addEventListener('input', renderFonts);
                fontSearch.addEventListener('focus', renderFonts);
                renderFonts();
                ul.appendChild(liFont);
                // Color submenu: color wheel + hex
                const liColor = document.createElement('li');
                liColor.textContent = 'Color';
                liColor.style.padding = '4px 8px';
                liColor.style.cursor = 'pointer';
                const colorSub = makeSubmenu(liColor);
                const colorRow = document.createElement('div');
                colorRow.style.display = 'flex';
                colorRow.style.alignItems = 'center';
                colorRow.style.gap = '6px';
                colorRow.style.marginBottom = '6px';
                const currentColor = (() => {{
                    try {{ return SVG.Color.toHex(style.color || '#000'); }} catch (e) {{ return '#000000'; }}
                }})();
                const colorInput = document.createElement('input');
                colorInput.type = 'color';
                colorInput.value = currentColor;
                const hexInput = document.createElement('input');
                hexInput.type = 'text';
                hexInput.value = currentColor;
                hexInput.maxLength = 7;
                hexInput.style.width = '80px';
                const applyHex = () => {{
                    let val = hexInput.value.trim();
                    if (!val.startsWith('#')) val = '#' + val;
                    if (/^#([0-9a-fA-F]{{3}}|[0-9a-fA-F]{{6}})$/.test(val)) {{
                        colorInput.value = val;
                        applyAndPersist({{ color: val }}, {{ color: val }});
                    }}
                }};
                colorInput.addEventListener('input', () => {{
                    hexInput.value = colorInput.value;
                    applyAndPersist({{ color: colorInput.value }}, {{ color: colorInput.value }});
                }});
                hexInput.addEventListener('change', applyHex);
                hexInput.addEventListener('keydown', (e) => {{
                    if (e.key === 'Enter') applyHex();
                }});
                [colorInput, hexInput].forEach(el => el.addEventListener('mousedown', (e) => e.stopPropagation()));
                colorRow.append(colorInput, hexInput);
                colorSub.appendChild(colorRow);
                const colorPalette = document.createElement('div');
                colorPalette.style.display = 'flex';
                colorPalette.style.flexWrap = 'wrap';
                colorPalette.style.gap = '6px';
                ['#000000','#333333','#666666','#999999','#FFFFFF','#AA0000','#D35400','#F1C40F','#27AE60','#2980B9','#8E44AD'].forEach(c => {{
                    const sw = document.createElement('div');
                    sw.style.width = '18px';
                    sw.style.height = '18px';
                    sw.style.border = c === '#FFFFFF' ? '1px solid #ccc' : '1px solid #666';
                    sw.style.background = c;
                    sw.style.cursor = 'pointer';
                    sw.addEventListener('mousedown', (e) => e.stopPropagation());
                    sw.addEventListener('click', (e) => {{
                        e.stopPropagation();
                        colorInput.value = c;
                        hexInput.value = c;
                        applyAndPersist({{ color: c }}, {{ color: c }});
                        colorSub.style.display = 'none';
                        menu.remove();
                    }});
                    colorPalette.appendChild(sw);
                }});
                colorSub.appendChild(colorPalette);
                ul.appendChild(liColor);
                // Size submenu: textbox + +/- buttons
                const liSize = document.createElement('li');
                liSize.textContent = 'Size';
                liSize.style.padding = '4px 8px';
                liSize.style.cursor = 'pointer';
                const sizeSub = makeSubmenu(liSize);
                const sizeRow = document.createElement('div');
                sizeRow.style.display = 'flex';
                sizeRow.style.alignItems = 'center';
                sizeRow.style.gap = '6px';
                const sizeInput = document.createElement('input');
                sizeInput.type = 'text';
                sizeInput.style.width = '70px';
                sizeInput.value = Number(style.fontSize) || baseTextStyle().fontSize || 14;
                const clampSize = (val) => Math.max(6, Math.min(200, val));
                const commitSize = (val) => {{
                    const num = Number(val);
                    if (!Number.isFinite(num)) return;
                    const clamped = clampSize(num);
                    sizeInput.value = clamped;
                    applyAndPersist({{ fontSize: `${{clamped}}px` }}, {{ fontSize: clamped }});
                }};
                const btnDec = document.createElement('button');
                btnDec.textContent = '-';
                btnDec.style.width = '32px';
                const btnInc = document.createElement('button');
                btnInc.textContent = '+';
                btnInc.style.width = '32px';
                [sizeInput, btnDec, btnInc].forEach(el => el.addEventListener('mousedown', (e) => e.stopPropagation()));
                sizeInput.addEventListener('change', () => commitSize(sizeInput.value));
                sizeInput.addEventListener('keydown', (e) => {{ if (e.key === 'Enter') commitSize(sizeInput.value); }});
                btnDec.addEventListener('click', () => commitSize((Number(sizeInput.value) || baseTextStyle().fontSize) - 1));
                btnInc.addEventListener('click', () => commitSize((Number(sizeInput.value) || baseTextStyle().fontSize) + 1));
                sizeRow.append(sizeInput, btnDec, btnInc);
                sizeSub.appendChild(sizeRow);
                ul.appendChild(liSize);
                // Highlight submenu
                const liHighlight = document.createElement('li');
                liHighlight.textContent = 'Highlight';
                liHighlight.style.padding = '4px 8px';
                liHighlight.style.cursor = 'pointer';
                const hlSub = makeSubmenu(liHighlight);
                const highlights = [
                    ['None', 'transparent'],
                    ['Yellow', '#FFF59D'],
                    ['Cyan', '#BBDEFB'],
                    ['Pink', '#F8BBD0'],
                    ['Orange', '#FFE0B2']
                ];
                highlights.forEach(([label,color]) => {{
                    const btn = document.createElement('div');
                    btn.textContent = label;
                    btn.style.padding = '4px 6px';
                    btn.style.cursor = 'pointer';
                    btn.addEventListener('mousedown', (e) => e.stopPropagation());
                    btn.addEventListener('click', (e) => {{
                        e.stopPropagation();
                        applyAndPersist({{ backgroundColor: color === 'transparent' ? 'transparent' : color }}, {{ highlight: color }});
                        hlSub.style.display = 'none';
                        menu.remove();
                    }});
                    hlSub.appendChild(btn);
                }});
                ul.appendChild(liHighlight);
                menu.appendChild(ul);
                // Inline style toggles (B / I / U)
                const toggleRow = document.createElement('div');
                toggleRow.style.display = 'flex';
                toggleRow.style.gap = '6px';
                toggleRow.style.padding = '6px 4px 0 4px';
                const makeToggle = (key, label, styleMapOn, patchKey) => {{
                    const btn = document.createElement('button');
                    btn.type = 'button';
                    btn.textContent = label;
                    btn.style.flex = '1';
                    btn.style.padding = '6px';
                    btn.style.cursor = 'pointer';
                    btn.style.border = '1px solid #ccc';
                    btn.style.background = '#f8f8f8';
                    btn.style.fontSize = '12px';
                    if (key === 'bold') btn.style.fontWeight = 'bold';
                    if (key === 'italic') btn.style.fontStyle = 'italic';
                    if (key === 'underline') btn.style.textDecoration = 'underline';
                    const currentOn = !!style[patchKey];
                    if (currentOn) btn.classList.add('active');
                    btn.addEventListener('mousedown', (e) => e.stopPropagation());
                    btn.addEventListener('click', (e) => {{
                        e.stopPropagation();
                        const nextOn = !btn.classList.contains('active');
                        btn.classList.toggle('active', nextOn);
                        const styleMap = nextOn ? styleMapOn : (key === 'underline' ? {{ textDecoration: 'none' }} : key === 'italic' ? {{ fontStyle: 'normal' }} : {{ fontWeight: 'normal' }});
                        const patch = {{ [patchKey]: nextOn }};
                        applyAndPersist(styleMap, patch);
                    }});
                    return btn;
                }};
                toggleRow.append(
                    makeToggle('bold', 'B', {{ fontWeight: 'bold' }}, 'bold'),
                    makeToggle('italic', 'I', {{ fontStyle: 'italic' }}, 'italic'),
                    makeToggle('underline', 'U', {{ textDecoration: 'underline' }}, 'underline')
                );
                menu.appendChild(toggleRow);
                document.body.appendChild(menu);
                const onDocDown = (e) => {{
                    if (!menu.contains(e.target)) {{
                        try {{ menu.remove(); }} catch (err) {{}}
                        document.removeEventListener('mousedown', onDocDown, true);
                    }}
                }};
                document.addEventListener('mousedown', onDocDown, true);
            }};
            const showTextBoxMenu = (evt, id, editor, isShape = false) => {{
                evt.preventDefault();
                evt.stopPropagation();
                removeExistingContextMenu();
                const tb = findTextBlockByDomId(id);
                if (!tb) return;
                const menu = document.createElement('div');
                menu.className = 'context-menu text-context-menu';
                menu.style.position = 'fixed';
                menu.style.left = `${{evt.clientX + menuOffsetX}}px`;
                menu.style.top = `${{evt.clientY + menuOffsetY}}px`;
                menu.style.backgroundColor = 'white';
                menu.style.border = '1px solid #ccc';
                menu.style.padding = '4px 6px';
                menu.style.fontSize = '12px';
                menu.style.zIndex = '1200';
                menu.style.minWidth = '180px';
                const updateBoxAppearance = () => {{
                    const group = draw.findOne(`[data-id="${{id}}"]`);
                    if (group) {{
                        const rect = group.findOne('[data-role="text-rect"]');
                        if (rect) rect.fill(tb.bgcolor || 'transparent');
                        const outline = group.findOne('[data-role="text-outline"]');
                        if (outline) outline.stroke({{ color: tb.border_color || 'transparent', width: tb.border_width || 1 }});
                        const ed = editor || group.node.querySelector('.mk-text-editor');
                        if (ed) {{
                            ed.style.background = tb.bgcolor || 'transparent';
                            applyStyleToEditor(ed, resolveTextStyle(tb));
                        }}
                    }}
                    applyTextBoxLayout(id, tb);
                    persistTextBlockChange(tb, 'format');
                }};
                const ul = document.createElement('ul');
                ul.style.listStyle = 'none';
                ul.style.margin = '0';
                ul.style.padding = '0';
                const makeSubmenu = (parentLi) => {{
                    const sub = document.createElement('div');
                    sub.className = 'context-submenu';
                    sub.style.position = 'absolute';
                    sub.style.left = '100%';
                    sub.style.top = '0';
                    sub.style.backgroundColor = 'white';
                    sub.style.border = '1px solid #ccc';
                    sub.style.padding = '6px';
                    sub.style.margin = '0';
                    sub.style.display = 'none';
                    sub.style.minWidth = '180px';
                    sub.style.boxShadow = '0 2px 6px rgba(0,0,0,0.15)';
                    parentLi.style.position = 'relative';
                    parentLi.addEventListener('mouseenter', () => sub.style.display = 'block');
                    parentLi.addEventListener('mouseleave', () => sub.style.display = 'none');
                    parentLi.appendChild(sub);
                    return sub;
                }};
                // Outline
                const liOutline = document.createElement('li');
                liOutline.textContent = 'Outline';
                liOutline.style.padding = '4px 8px';
                liOutline.style.cursor = 'pointer';
                const outlineSub = makeSubmenu(liOutline);
                // Outline color
                const outlineColor = document.createElement('div');
                outlineColor.textContent = 'Color';
                outlineColor.style.padding = '4px 6px';
                outlineColor.style.cursor = 'default';
                const ocRow = document.createElement('div');
                ocRow.style.display = 'flex';
                ocRow.style.alignItems = 'center';
                ocRow.style.gap = '6px';
                ocRow.style.marginTop = '4px';
                const ocInput = document.createElement('input');
                ocInput.type = 'color';
                ocInput.value = tb.border_color && tb.border_color !== 'transparent' ? tb.border_color : '#000000';
                const ocHex = document.createElement('input');
                ocHex.type = 'text';
                ocHex.maxLength = 7;
                ocHex.value = tb.border_color && tb.border_color !== 'transparent' ? tb.border_color : '#000000';
                ocHex.style.width = '80px';
                const ocNoneLabel = document.createElement('label');
                ocNoneLabel.style.display = 'flex';
                ocNoneLabel.style.alignItems = 'center';
                ocNoneLabel.style.gap = '6px';
                ocNoneLabel.style.padding = '4px 6px';
                const ocNoneRadio = document.createElement('input');
                ocNoneRadio.type = 'radio';
                ocNoneRadio.name = `outline_none_${id}`;
                ocNoneRadio.checked = !tb.border_color || tb.border_color === 'transparent';
                const ocNoneText = document.createElement('span');
                ocNoneText.textContent = 'Transparent';
                ocNoneLabel.append(ocNoneRadio, ocNoneText);
                const applyOutlineColor = (val) => {{
                    tb.border_color = val;
                    ocNoneRadio.checked = (val === 'transparent');
                    updateBoxAppearance();
                }};
                const tryOcHex = () => {{
                    let val = ocHex.value.trim();
                    if (!val.startsWith('#')) val = '#' + val;
                    if (/^#([0-9a-fA-F]{{3}}|[0-9a-fA-F]{{6}})$/.test(val)) {{
                        ocInput.value = val;
                        applyOutlineColor(val);
                    }}
                }};
                ocInput.addEventListener('input', () => {{
                    ocHex.value = ocInput.value;
                    applyOutlineColor(ocInput.value);
                    ocNoneRadio.checked = false;
                }});
                ocHex.addEventListener('change', tryOcHex);
                ocHex.addEventListener('keydown', (e) => {{ if (e.key === 'Enter') tryOcHex(); }});
                ocNoneRadio.addEventListener('mousedown', (e) => e.stopPropagation());
                ocNoneRadio.addEventListener('click', (e) => {{
                    e.stopPropagation();
                    applyOutlineColor('transparent');
                    ocHex.value = '#000000';
                    ocInput.value = '#000000';
                }});
                ocRow.append(ocInput, ocHex);
                outlineSub.appendChild(outlineColor);
                outlineSub.appendChild(ocRow);
                outlineSub.appendChild(ocNoneLabel);
                // Thickness
                const thickRow = document.createElement('div');
                thickRow.style.display = 'flex';
                thickRow.style.alignItems = 'center';
                thickRow.style.gap = '6px';
                thickRow.style.marginTop = '8px';
                const thickLabel = document.createElement('span');
                thickLabel.textContent = 'Thickness';
                thickLabel.style.fontSize = '11px';
                const thickInput = document.createElement('input');
                thickInput.type = 'number';
                thickInput.min = '0';
                thickInput.max = '20';
                thickInput.step = '0.5';
                thickInput.value = tb.border_width || 1;
                const applyThickness = () => {{
                    const val = Number(thickInput.value);
                    if (Number.isFinite(val)) {{
                        tb.border_width = Math.max(0, Math.min(20, val));
                        thickInput.value = tb.border_width;
                        updateBoxAppearance();
                    }}
                }};
                thickInput.addEventListener('change', applyThickness);
                thickInput.addEventListener('keydown', (e) => {{ if (e.key === 'Enter') applyThickness(); }});
                thickRow.append(thickLabel, thickInput);
                outlineSub.appendChild(thickRow);
                ul.appendChild(liOutline);
                // Background color
                const liBg = document.createElement('li');
                liBg.textContent = 'Color';
                liBg.style.padding = '4px 8px';
                liBg.style.cursor = 'pointer';
                const bgSub = makeSubmenu(liBg);
                const bgRow = document.createElement('div');
                bgRow.style.display = 'flex';
                bgRow.style.alignItems = 'center';
                bgRow.style.gap = '6px';
                bgRow.style.marginBottom = '6px';
                const bgInput = document.createElement('input');
                bgInput.type = 'color';
                bgInput.value = tb.bgcolor && tb.bgcolor !== 'transparent' ? tb.bgcolor : '#ffffff';
                const bgHex = document.createElement('input');
                bgHex.type = 'text';
                bgHex.maxLength = 7;
                bgHex.style.width = '80px';
                bgHex.value = tb.bgcolor && tb.bgcolor !== 'transparent' ? tb.bgcolor : '#ffffff';
                const applyBg = (val) => {{
                    tb.bgcolor = val;
                    updateBoxAppearance();
                }};
                const tryBgHex = () => {{
                    let val = bgHex.value.trim();
                    if (!val.startsWith('#')) val = '#' + val;
                    if (/^#([0-9a-fA-F]{{3}}|[0-9a-fA-F]{{6}})$/.test(val)) {{
                        bgInput.value = val;
                        applyBg(val);
                    }}
                }};
                bgInput.addEventListener('input', () => {{
                    bgHex.value = bgInput.value;
                    applyBg(bgInput.value);
                }});
                bgHex.addEventListener('change', tryBgHex);
                bgHex.addEventListener('keydown', (e) => {{ if (e.key === 'Enter') tryBgHex(); }});
                bgRow.append(bgInput, bgHex);
                const noneBg = document.createElement('label');
                noneBg.style.display = 'flex';
                noneBg.style.alignItems = 'center';
                noneBg.style.gap = '6px';
                noneBg.style.padding = '4px 6px';
                const noneRadio = document.createElement('input');
                noneRadio.type = 'radio';
                noneRadio.name = `bg_none_${{id}}`;
                noneRadio.checked = !tb.bgcolor || tb.bgcolor === 'transparent';
                noneRadio.addEventListener('mousedown', (e) => e.stopPropagation());
                noneRadio.addEventListener('click', (e) => {{
                    e.stopPropagation();
                    tb.bgcolor = 'transparent';
                    updateBoxAppearance();
                    bgSub.style.display = 'none';
                    menu.remove();
                }});
                const noneText = document.createElement('span');
                noneText.textContent = 'Transparent';
                noneBg.append(noneRadio, noneText);
                bgSub.appendChild(bgRow);
                bgSub.appendChild(noneBg);
                ul.appendChild(liBg);
                // Alignment with horizontal/vertical submenus (skip for shapes)
                if (!isShape) {{
                    const liAlign = document.createElement('li');
                    liAlign.textContent = 'Alignment';
                    liAlign.style.padding = '4px 8px';
                    liAlign.style.cursor = 'pointer';
                    const alignSub = makeSubmenu(liAlign);
                    const liH = document.createElement('div');
                    liH.textContent = 'Horizontal';
                    liH.style.padding = '4px 6px';
                    liH.style.cursor = 'pointer';
                    const hSub = makeSubmenu(liH);
                    ['left','center','right'].forEach(key => {{
                        const item = document.createElement('div');
                        item.textContent = key.charAt(0).toUpperCase() + key.slice(1);
                        item.style.padding = '4px 6px';
                        item.style.cursor = 'pointer';
                        item.addEventListener('mousedown', (e) => e.stopPropagation());
                        item.addEventListener('click', (e) => {{
                            e.stopPropagation();
                            tb.text_style = Object.assign(resolveTextStyle(tb), {{ align: key }});
                            applyStyleToEditor(editor, tb.text_style);
                            updateBoxAppearance();
                            alignSub.style.display = 'none';
                            menu.remove();
                        }});
                        hSub.appendChild(item);
                    }});
                    alignSub.appendChild(liH);
                    const liV = document.createElement('div');
                    liV.textContent = 'Vertical';
                    liV.style.padding = '4px 6px';
                    liV.style.cursor = 'pointer';
                    const vSub = makeSubmenu(liV);
                    [['top','Top'],['center','Center'],['bottom','Bottom']].forEach(([key,label]) => {{
                        const item = document.createElement('div');
                        item.textContent = label;
                        item.style.padding = '4px 6px';
                        item.style.cursor = 'pointer';
                        item.addEventListener('mousedown', (e) => e.stopPropagation());
                        item.addEventListener('click', (e) => {{
                            e.stopPropagation();
                            tb.text_style = Object.assign(resolveTextStyle(tb), {{ vertical: key }});
                            applyStyleToEditor(editor, tb.text_style);
                            updateBoxAppearance();
                            alignSub.style.display = 'none';
                            menu.remove();
                        }});
                        vSub.appendChild(item);
                    }});
                    alignSub.appendChild(liV);
                    ul.appendChild(liAlign);
                }}
                menu.appendChild(ul);
                document.body.appendChild(menu);
                const onDocDown = (e) => {{
                    if (!menu.contains(e.target)) {{
                        try {{ menu.remove(); }} catch (err) {{}}
                        document.removeEventListener('mousedown', onDocDown, true);
                    }}
                }};
                document.addEventListener('mousedown', onDocDown, true);
            }};
            // Keep the background fixed; shift all interactive layers by the inverse offset
            foregroundGroup.translate(fgOffsetX, fgOffsetY);
            legendCardLayer.translate(fgOffsetX, fgOffsetY);
            groupBackgroundLayer.translate(fgOffsetX, fgOffsetY);
            if (!showArrows) {{
                arrowGroup.clear();
                handleGroup.clear();
                arrowHandleGroups = {{}};
            }}

            const updateHandleDists = (protboxId) => {{
                let northHas = false, southHas = false, westHas = false, eastHas = false;
                const snapPoints = protboxSnapPoints[protboxId];
                if (!snapPoints) return;
                elementGroups[protboxId].forEach(el => {{
                    if (el.element.attr('data-type') === 'ptm-shape') {{
                        const isCircle = el.element.type === 'circle';
                        const ptmX = isCircle ? el.element.cx() : el.element.x() + (el.element.width() / 2);
                        const ptmY = isCircle ? el.element.cy() : el.element.y() + (el.element.height() / 2);
                        for (const key in snapPoints) {{
                            const sp = snapPoints[key];
                            const dist = Math.sqrt((ptmX - sp.x)**2 + (ptmY - sp.y)**2);
                            if (dist < 1) {{
                                if (key[0] === 'N') northHas = true;
                                else if (key[0] === 'S') southHas = true;
                                else if (key[0] === 'W') westHas = true;
                                else if (key[0] === 'E') eastHas = true;
                            }}
                        }}
                    }}
                }});
                const configuredDistance = (side, hasPtm) => {{
                    const key = `protein_handle_${{side.toLowerCase()}}_${{hasPtm ? 'ptm' : 'non_ptm'}}`;
                    const value = Number(activeAppearance && activeAppearance[key]);
                    return Number.isFinite(value) ? Math.max(0, value) : (hasPtm ? 10 : 5);
                }};
                protboxHandleDists[protboxId] = {{
                    North: configuredDistance('North', northHas),
                    South: configuredDistance('South', southHas),
                    West: configuredDistance('West', westHas),
                    East: configuredDistance('East', eastHas),
                }};
                elementGroups[protboxId].forEach(el => {{
                    const type = el.element.attr('data-type');
                    const id_ = el.element.attr('data-id');
                    if (type === 'handle-line') {{
                        let dist = 5;
                        const pb = protboxMap[protboxId];
                        const x = pb.x, y = pb.y, width = pb.width, height = pb.height;
                        if (id_.endsWith('_north_line')) {{dist = protboxHandleDists[protboxId].North;el.element.plot(x, y - dist, x + width, y - dist);}} 
                        else if (id_.endsWith('_south_line')) {{dist = protboxHandleDists[protboxId].South;el.element.plot(x, y + height + dist, x + width, y + height + dist);}} 
                        else if (id_.endsWith('_west_line')) {{dist = protboxHandleDists[protboxId].West;el.element.plot(x - dist, y, x - dist, y + height);}} 
                        else if (id_.endsWith('_east_line')) {{dist = protboxHandleDists[protboxId].East;el.element.plot(x + width + dist, y, x + width + dist, y + height);}}
                    }}
                }});
            }};
            const showRelatedHandles = (arrowId, visited = new Set()) => {{
                if (visited.has(arrowId)) return;
                visited.add(arrowId);
                const group = ensureArrowHandleGroup(arrowId);
                if (group) {{
                    group.headHitbox?.attr({{ 'pointer-events': 'all' }});
                    group.startHandle?.show();
                    group.endHandle?.show();
                    group.midHandle?.show();
                    bringArrowControlsToFront(arrowId);
                }}
                const arrow = getArrowById(arrowId);
                if (arrow) {{
                    if (arrow.attached_arrow_1) {{
                        ensureArrowHandleGroup(arrow.attached_arrow_1);
                        const mh = arrowHandleGroups[arrow.attached_arrow_1]?.[`${{arrow.attached_end_1}}Handle`];
                        mh?.show();
                        showRelatedHandles(arrow.attached_arrow_1, visited);
                    }}
                    if (arrow.attached_arrow_2) {{
                        ensureArrowHandleGroup(arrow.attached_arrow_2);
                        const mh = arrowHandleGroups[arrow.attached_arrow_2]?.[`${{arrow.attached_end_2}}Handle`];
                        mh?.show();
                        showRelatedHandles(arrow.attached_arrow_2, visited);
                    }}
                }}
                if (attachedBy[arrowId]) {{
                    ['start', 'end'].forEach(endType => {{
                        if (attachedBy[arrowId][endType]) {{
                            attachedBy[arrowId][endType].forEach(slaveInfo => {{
                                const sId = slaveInfo.slave;
                                ensureArrowHandleGroup(sId);
                                const freeEnd = slaveInfo.slaveEnd === 'start' ? 'endHandle' : 'startHandle';
                                arrowHandleGroups[sId]?.[freeEnd]?.show();
                                bringArrowControlsToFront(sId);
                                showRelatedHandles(sId, visited);
                            }});
                        }}
                    }});
                }}
            }};
            const hideRelatedHandles = (arrowId, visited = new Set()) => {{
                if (visited.has(arrowId)) return;
                visited.add(arrowId);
                const group = arrowHandleGroups[arrowId];
                if (group) {{
                    group.headHitbox?.attr({{ 'pointer-events': 'all' }});
                    group.startHandle?.hide();
                    group.endHandle?.hide();
                    group.midHandle?.hide();
                }}
                const arrow = getArrowById(arrowId);
                if (arrow) {{
                    if (arrow.attached_arrow_1) {{
                        const mh = arrowHandleGroups[arrow.attached_arrow_1]?.[`${{arrow.attached_end_1}}Handle`];
                        mh?.hide();
                        hideRelatedHandles(arrow.attached_arrow_1, visited);
                    }}
                    if (arrow.attached_arrow_2) {{
                        const mh = arrowHandleGroups[arrow.attached_arrow_2]?.[`${{arrow.attached_end_2}}Handle`];
                        mh?.hide();
                        hideRelatedHandles(arrow.attached_arrow_2, visited);
                    }}
                }}
                if (attachedBy[arrowId]) {{
                    ['start', 'end'].forEach(endType => {{
                        if (attachedBy[arrowId][endType]) {{
                            attachedBy[arrowId][endType].forEach(slaveInfo => {{
                                const sId = slaveInfo.slave;
                                const freeEnd = slaveInfo.slaveEnd === 'start' ? 'endHandle' : 'startHandle';
                                arrowHandleGroups[sId]?.[freeEnd]?.hide();
                                hideRelatedHandles(sId, visited);
                            }});
                        }}
                    }});
                }}
            }};
            const refreshArrowSideHandleVisibility = () => {{
                Object.values(elementGroups || {{}}).forEach(group => {{
                    group.forEach(el => {{
                        const dtype = el?.element?.attr && el.element.attr('data-type');
                        if (typeof dtype === 'string' && dtype.startsWith('handle-')) {{
                            el.element.hide();
                        }}
                    }});
                }});
                if (selectedType === 'prot-box' && selectedId && elementGroups[selectedId]) {{
                    if (!arrowSideSnapEnabled) return;
                    elementGroups[selectedId].forEach(el => {{
                        const dtype = el?.element?.attr && el.element.attr('data-type');
                        if (typeof dtype === 'string' && dtype.startsWith('handle-')) {{
                            el.element.show();
                        }}
                    }});
                }} else if (selectedType === 'arrow' && selectedId) {{
                    showRelatedHandles(selectedId);
                }} else if ((selectedType === 'arrow-start' || selectedType === 'arrow-end' || selectedType === 'arrow-mid') && selectedId) {{
                    showRelatedHandles(selectedId.replace(/_(start|end|mid)$/, ''));
                }}
            }};
            const setGroupStrokeColor = (group, role, color = null) => {{
                if (!group || typeof group.findOne !== 'function') return;
                const target = group.findOne(`[data-role="${{role}}"]`);
                if (!target) return;
                const originalColor = target.attr('data-original-stroke') || '#000';
                const originalWidth = parseFloat(target.attr('data-original-stroke-width')) || 1;
                const width = appearanceOutlineWidth(role === 'compound-shape' ? 'metabolite_outline_width' : '', originalWidth);
                if (color) {{
                    target.stroke({{ color, width }});
                }} else {{
                    target.stroke({{ color: originalColor, width }});
                }}
            }};
            const appearanceOutlineWidth = (key, fallback) => {{
                const value = key ? Number(activeAppearance && activeAppearance[key]) : NaN;
                return Number.isFinite(value) && value >= 0 ? value : fallback;
            }};
            const setGroupLabelColor = (group, labelType, color = null) => {{
                if (!group || typeof group.findOne !== 'function') return;
                const label = group.findOne(`[data-type="${{labelType}}"]`);
                if (!label) return;
                const original = label.attr('data-original-fill') || '#000';
                // Deselecting returns to the More popup's Fixed color when it is on, else the drawn color.
                const fixed = labelType === 'compound-label' && activeAppearance
                    && activeAppearance.metabolite_text_enabled === true ? activeAppearance.metabolite_text : null;
                label.fill(color || fixed || original);
            }};
            const updateCompoundSelectionStyle = (group, active) => {{
                setGroupStrokeColor(group, 'compound-shape', active ? 'red' : null);
                setGroupLabelColor(group, 'compound-label', active ? 'red' : null);
                if (group?.attr?.('data-type') === 'figure-key') {{
                    group.find('[data-type="legend-resize"], [data-type="legend-outline"]').forEach(part => active ? part.show() : part.hide());
                }}
                try {{
                    const lbl = group && group.findOne ? group.findOne('[data-type="compound-label"]') : null;
                    if (lbl && lbl.font) lbl.font({{ weight: 'normal' }});
                }} catch (err) {{}}
            }};
            const addLegendResizeHandle = (group, image) => {{
                const baseWidth = image.width(), baseHeight = image.height();
                group.attr({{'data-legend-base-width': baseWidth, 'data-legend-base-height': baseHeight}});
                const outline = group.rect(image.width() + 6, image.height() + 6)
                    .fill('none').stroke({{color:'#334155', width:1, dasharray:'5,4'}})
                    .attr({{'data-type':'legend-outline', 'pointer-events':'none'}}).hide();
                const corners = [['nw',-1,-1], ['ne',1,-1], ['sw',-1,1], ['se',1,1]];
                const handles = corners.map(([name]) => {{
                    const handle = group.circle(9).fill('#ffffff').stroke({{color:'#2563eb', width:2}})
                        .attr({{'data-type':'legend-resize', 'data-corner':name, 'aria-label':'Resize legend sticker'}}).hide();
                    handle.node.style.cursor = name === 'nw' || name === 'se' ? 'nwse-resize' : 'nesw-resize';
                    return handle;
                }});
                const positionControls = () => {{
                    const left = image.x() - 3, top = image.y() - 3;
                    const width = image.width() + 6, height = image.height() + 6;
                    outline.size(width, height).move(left, top);
                    handles.forEach((handle, index) => {{
                        const [, sx, sy] = corners[index];
                        handle.center(left + (sx > 0 ? width : 0), top + (sy > 0 ? height : 0));
                    }});
                }};
                positionControls();
                group.node.addEventListener('contextmenu', event => {{
                    event.preventDefault(); event.stopPropagation();
                    selectElement(group, 'figure-key', group.attr('data-id'));
                    window.mkLegendMenu?.showContextMenu(event, {{
                        getPercent: () => 100 * image.width() / baseWidth,
                        setPercent: value => {{
                            const cx = image.x() + image.width() / 2, cy = image.y() + image.height() / 2;
                            const scale = value / 100;
                            image.size(baseWidth * scale, baseHeight * scale)
                                .move(cx - baseWidth * scale / 2, cy - baseHeight * scale / 2);
                            positionControls();
                        }},
                        delete: () => {{ deleteFigureKeyById(group.attr('data-id')); deselectElement(); }}
                    }});
                }});
                handles.forEach((handle, index) => handle.node.addEventListener('mousedown', event => {{
                    if (event.button !== 0) return;
                    event.preventDefault(); event.stopPropagation();
                    const [, sx, sy] = corners[index];
                    const width = image.width(), height = image.height();
                    const anchorX = image.x() + (sx > 0 ? 0 : width);
                    const anchorY = image.y() + (sy > 0 ? 0 : height);
                    const screenToCanvas = mouse => {{
                        const point = draw.node.createSVGPoint();
                        point.x = mouse.clientX; point.y = mouse.clientY;
                        return point.matrixTransform(figureKeyGroup.node.getScreenCTM().inverse());
                    }};
                    const move = mouse => {{
                        const point = screenToCanvas(mouse);
                        const vx = sx * width, vy = sy * height;
                        const scale = Math.max(0.2, Math.min(8, ((point.x - anchorX) * vx + (point.y - anchorY) * vy) / (vx * vx + vy * vy)));
                        image.size(width * scale, height * scale)
                            .move(anchorX + (sx < 0 ? -width * scale : 0), anchorY + (sy < 0 ? -height * scale : 0));
                        positionControls();
                    }};
                    const finish = () => {{
                        window.removeEventListener('mousemove', move);
                        window.removeEventListener('mouseup', finish);
                    }};
                    window.addEventListener('mousemove', move);
                    window.addEventListener('mouseup', finish, {{once:true}});
                }}));
            }};
            // Legend card (mk_legend_menu.js legendCard): every sticker for this pathway in one card.
            // The stickers keep their size; dragging a side or corner re-packs them into the row
            // layout nearest the dragged size, so the card stays just big enough for its contents.
            const legendCardHref = (markup) => 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(markup);
            const currentLegendContext = () => (typeof viewerControlApi.getLegendContext === 'function' ? viewerControlApi.getLegendContext() : {{}});
            // Side handles (small bars) reshape the card by changing its number of columns;
            // corner handles scale the whole card, stickers included, keeping its layout.
            // The card's own sticker text and settings (flat; see mk_legend_menu.js decodeCardOverrides).
            const getLegendCardOverrides = (group) => {{
                try {{ return JSON.parse(group.attr('data-legend-overrides') || '{{}}') || {{}}; }} catch (_) {{ return {{}}; }}
            }};
            const findLegendPopup = (suffix) => {{
                const scope = draw.node.closest('.tab-pane') || document;
                return document.getElementById(`${{exportKey}}_${{suffix}}`)
                    || scope.querySelector(`.mk-legend-popup[id$="_${{suffix}}"]`)
                    || document.querySelector(`.mk-legend-popup[id$="_${{suffix}}"]`);
            }};
            const addLegendCardHandles = (group, image) => {{
                const outline = group.rect(image.width() + 6, image.height() + 6)
                    .fill('none').stroke({{color:'#334155', width:1, dasharray:'5,4'}})
                    .attr({{'data-type':'legend-outline', 'pointer-events':'none'}}).hide();
                const spots = [['nw',-1,-1], ['n',0,-1], ['ne',1,-1], ['e',1,0], ['se',1,1], ['s',0,1], ['sw',-1,1], ['w',-1,0]];
                const cursors = {{nw:'nwse-resize', se:'nwse-resize', ne:'nesw-resize', sw:'nesw-resize', n:'ns-resize', s:'ns-resize', e:'ew-resize', w:'ew-resize'}};
                const handles = spots.map(([name, sx, sy]) => {{
                    const isCorner = sx !== 0 && sy !== 0;
                    const handle = (isCorner ? group.circle(9) : group.rect(sx === 0 ? 14 : 6, sx === 0 ? 6 : 14).radius(1.5))
                        .fill('#ffffff').stroke({{color:'#2563eb', width:2}})
                        .attr({{'data-type':'legend-resize', 'data-corner':name,
                            'aria-label': isCorner ? 'Resize legend card' : 'Reshape legend card'}}).hide();
                    handle.node.style.cursor = cursors[name];
                    return handle;
                }});
                const positionControls = () => {{
                    const left = image.x() - 3, top = image.y() - 3;
                    const width = image.width() + 6, height = image.height() + 6;
                    outline.size(width, height).move(left, top);
                    handles.forEach((handle, index) => {{
                        const [, sx, sy] = spots[index];
                        handle.center(left + width * (sx + 1) / 2, top + height * (sy + 1) / 2);
                    }});
                }};
                positionControls();
                // Redraw with new sticker text/settings, keeping the card's top-left corner, columns and scale.
                const applyCardOverrides = (overrides) => {{
                    group.attr('data-legend-overrides', JSON.stringify(overrides || {{}}));
                    const scale = Number(group.attr('data-legend-scale')) || 1;
                    const card = window.mkLegendMenu?.legendCard(currentLegendContext(), {{
                        columns: Number(group.attr('data-legend-columns')), overrides: overrides || {{}}
                    }});
                    if (!card) return;
                    image.node.setAttribute('href', legendCardHref(card.markup));
                    image.size(card.width * scale, card.height * scale);
                    positionControls();
                }};
                group.node.addEventListener('contextmenu', event => {{
                    event.preventDefault(); event.stopPropagation();
                    selectElement(group, 'figure-key', group.attr('data-id'));
                    // No Size entry: the card is scaled with its corner handles.
                    window.mkLegendMenu?.showContextMenu(event, {{
                        settings: () => {{
                            const popup = findLegendPopup('viewer_legend_menu');
                            if (!popup) return;
                            window.mkLegendMenu?.openCardSettings(popup.id, viewerControlApi, {{
                                context: currentLegendContext(),
                                overrides: getLegendCardOverrides(group),
                                apply: applyCardOverrides
                            }});
                        }},
                        delete: () => {{ deleteFigureKeyById(group.attr('data-id')); deselectElement(); }}
                    }});
                }});
                handles.forEach((handle, index) => handle.node.addEventListener('mousedown', event => {{
                    if (event.button !== 0) return;
                    event.preventDefault(); event.stopPropagation();
                    const [, sx, sy] = spots[index];
                    const isCorner = sx !== 0 && sy !== 0;
                    const left = image.x(), top = image.y();
                    const right = left + image.width(), bottom = top + image.height();
                    const startScale = Number(group.attr('data-legend-scale')) || 1;
                    const context = currentLegendContext();
                    let lastMarkup = '';
                    const screenToCanvas = mouse => {{
                        const point = draw.node.createSVGPoint();
                        point.x = mouse.clientX; point.y = mouse.clientY;
                        return point.matrixTransform(legendCardLayer.node.getScreenCTM().inverse());
                    }};
                    const move = mouse => {{
                        const point = screenToCanvas(mouse);
                        let card = null, scale = startScale;
                        if (isCorner) {{
                            // Scale about the opposite corner, as the other stickers do.
                            const anchorX = sx > 0 ? left : right, anchorY = sy > 0 ? top : bottom;
                            const vx = sx * (right - left), vy = sy * (bottom - top);
                            const factor = ((point.x - anchorX) * vx + (point.y - anchorY) * vy) / (vx * vx + vy * vy);
                            scale = Math.max(0.2, Math.min(8, startScale * factor));
                            card = window.mkLegendMenu?.legendCard(context, {{ columns: Number(group.attr('data-legend-columns')), overrides: getLegendCardOverrides(group) }});
                        }} else {{
                            const width = sx < 0 ? right - point.x : (sx > 0 ? point.x - left : right - left);
                            const height = sy < 0 ? bottom - point.y : (sy > 0 ? point.y - top : bottom - top);
                            card = window.mkLegendMenu?.legendCard(context, {{
                                width: Math.max(10, width) / scale, height: Math.max(10, height) / scale,
                                prefer: sx === 0 ? 'height' : 'width', overrides: getLegendCardOverrides(group)
                            }});
                        }}
                        if (!card) return;
                        if (card.markup !== lastMarkup) {{
                            image.node.setAttribute('href', legendCardHref(card.markup));
                            lastMarkup = card.markup;
                        }}
                        group.attr({{'data-legend-columns': card.columns, 'data-legend-scale': scale}});
                        const width = card.width * scale, height = card.height * scale;
                        image.size(width, height).move(sx < 0 ? right - width : left, sy < 0 ? bottom - height : top);
                        positionControls();
                    }};
                    const finish = () => {{
                        window.removeEventListener('mousemove', move);
                        window.removeEventListener('mouseup', finish);
                    }};
                    window.addEventListener('mousemove', move);
                    window.addEventListener('mouseup', finish, {{once:true}});
                }}));
            }};
            const updateTextBoxSelectionStyle = (group, active) => {{
                setGroupStrokeColor(group, 'text-outline', active ? 'red' : null);
                setGroupLabelColor(group, 'text-label', active ? 'red' : null);
                try {{
                    const lbl = group && group.findOne ? group.findOne('[data-type="text-label"]') : null;
                    if (lbl && lbl.font) lbl.font({{ weight: 'normal' }});
                }} catch (err) {{}}
                try {{
                    const gid = group?.attr ? group.attr('data-id') : null;
                    if (gid) {{
                        const shouldShowHandles = !!active && (!groupsForEntry('text-box', gid) || isEntryInsideActiveGroup({{ type: 'text-box', id: gid }}));
                        ensureTextHandles(gid, findTextBlockByDomId(gid));
                        toggleTextHandles(gid, shouldShowHandles);
                    }}
                }} catch (err) {{}}
            }};
            const selectionKey = (type, id) => `${{type || ''}}::${{id || ''}}`;
            const shouldShowGroupMenu = (type, id, protboxId = null) => {{
                if (selectionMap.size <= 1) return false;
                const key = selectionKey(type, id);
                const protKey = protboxId ? selectionKey('prot-box', protboxId) : null;
                return selectionMap.has(key) || (protKey && selectionMap.has(protKey));
            }};
            const isEntryInsideActiveGroup = (entry) => {{
                if (!entry || !activeGroupEditId) return false;
                if (entry.type === 'group') {{
                    return entry.id === activeGroupEditId || isGroupDescendant(entry.id, activeGroupEditId);
                }}
                const membership = groupsForEntry(entry.type, entry.id);
                if (!membership || !membership.size) return false;
                for (const gid of membership) {{
                    if (gid === activeGroupEditId || isGroupDescendant(gid, activeGroupEditId)) return true;
                }}
                return false;
            }};
            const applySelectionStyles = (entry, asPrimary = false) => {{
                if (!entry || !entry.element) return;
                const {{ element, type, id, protboxId }} = entry;
                let selectionVisual = null;
                if (type === 'compound' || type === 'figure-key') {{
                    updateCompoundSelectionStyle(element, true);
                }} else if (type === 'text-box') {{
                    updateTextBoxSelectionStyle(element, true);
                }} else if (type === 'group') {{
                    const vis = ensureGroupVisual(id);
                    vis.box.stroke({{ color: 'red', width: 1.25, dasharray: '4,2' }}).show();
                    vis.hit.show();
                    selectionVisual = vis.box;
                }} else if (type === 'arrow') {{
                    selectionVisual = draw.findOne(`[data-id="${{id}}"]`);
                    const arrow = getArrowById(id);
                    selectionVisual?.stroke({{ color: arrow?.color || 'black', width: 2 }});
                }} else if (type === 'arrow-start' || type === 'arrow-end') {{
                    element.fill('red').stroke({{ color: 'red', width: 2 }});
                }} else if (type === 'arrow-mid') {{
                    element.fill('#2563eb').stroke({{ color: '#2563eb', width: 2 }});
                }} else if (type === 'ptm-label') {{
                    element.stroke({{ color: 'none' }});
                }} else {{
                    const key = type === 'prot-box' ? 'protein_outline_width' : type === 'ptm-shape' ? 'ptm_outline_width' : '';
                    element.stroke({{ color: 'red', width: appearanceOutlineWidth(key, Number(element.attr('stroke-width')) || 1) }});
                }}
                if (asPrimary && type === 'prot-box' && id && elementGroups[id]) {{
                    elementGroups[id].forEach(el => {{
                        const dtype = el.element.attr('data-type');
                        if (dtype === 'ptm-snap-circle' || (arrowSideSnapEnabled && dtype.startsWith('handle-'))) {{
                            el.element.show();
                        }}
                    }});
                }}
                if (asPrimary && type === 'arrow') {{
                    const arrowId = id;
                    Object.values(elementGroups).forEach(group => group.forEach(el => el.element.attr('data-type').startsWith('handle-') && el.element.hide()));
                    showRelatedHandles(arrowId);
                }} else if (asPrimary && (type === 'arrow-start' || type === 'arrow-end' || type === 'arrow-mid')) {{
                    const arrowId = id.replace(/_(start|end|mid)$/, '');
                    const arrowEl = draw.findOne(`[data-id="${{arrowId}}"]`) || element;
                    const arrowBounds = getScreenBounds(arrowEl);
                    const arrowEnds = [];
                    const endFromHandle = (h) => {{
                        const hb = getScreenBounds(h);
                        return hb ? {{ x: (hb.left + hb.right) / 2, y: (hb.top + hb.bottom) / 2 }} : null;
                    }};
                    const handleGrp = arrowHandleGroups[arrowId];
                    if (handleGrp?.startHandle) {{
                        const p = endFromHandle(handleGrp.startHandle); if (p) arrowEnds.push(p);
                    }}
                    if (handleGrp?.endHandle) {{
                        const p = endFromHandle(handleGrp.endHandle); if (p) arrowEnds.push(p);
                    }}
                    if (!arrowEnds.length && arrowBounds) {{
                        const cy = (arrowBounds.top + arrowBounds.bottom) / 2;
                        arrowEnds.push({{ x: arrowBounds.left, y: cy }});
                        arrowEnds.push({{ x: arrowBounds.right, y: cy }});
                    }}
                    const radiusPx = 50;
                    Object.values(elementGroups).forEach(group => group.forEach(el => {{
                        if (!el.element.attr('data-type').startsWith('handle-')) return;
                        if (!arrowSideSnapEnabled || !arrowEnds.length) {{ el.element.hide(); return; }}
                        const hb = getScreenBounds(el.element);
                        if (!hb) {{ el.element.hide(); return; }}
                        const hx = (hb.left + hb.right) / 2;
                        const hy = (hb.top + hb.bottom) / 2;
                        const within = arrowEnds.some(p => Math.hypot(hx - p.x, hy - p.y) <= radiusPx);
                        if (within) el.element.show(); else el.element.hide();
                    }}));
                    showRelatedHandles(arrowId);
                }}
                entry.visual = selectionVisual;
            }};
            const clearSelectionStyles = (entry) => {{
                if (!entry || !entry.element) return;
                const {{ element, type, id }} = entry;
                if (type === 'compound' || type === 'figure-key') {{
                    updateCompoundSelectionStyle(element, false);
                }} else if (type === 'text-box') {{
                    updateTextBoxSelectionStyle(element, false);
                }} else if (type === 'group') {{
                    const vis = groupVisuals[id];
                    if (vis) {{
                        vis.box.stroke({{ color: '#666', width: 1, dasharray: '5,5' }});
                    }}
                }} else if (type === 'arrow') {{
                    const arrow = getArrowById(id);
                    entry.visual?.stroke({{ color: arrow?.color || 'black', width: 1 }});
                }} else if (type === 'arrow-start' || type === 'arrow-end') {{
                    element.stroke({{ color: 'black', width: 1 }});
                    element.fill('red');
                }} else if (type === 'arrow-mid') {{
                    const arrowId = id.replace(/_mid$/, '');
                    const arrow = getArrowById(arrowId);
                    element.stroke({{ color: 'white', width: 1.1 }});
                    element.fill(isArrowBent(arrow) ? '#2563eb' : '#94a3b8');
                }} else if (type === 'ptm-label') {{
                    element.stroke({{ color: 'none' }});
                }} else if (type === 'prot-box') {{
                    const pb = protBoxes.find(p => p.protbox_id === id);
                    const selected = currentSelected[id] || pb?.selected_uniprot || pb?.proteins?.[0] || '';
                    const prot = proteinForProtbox(id, selected);
                    if (temporalModeEnabled()) {{
                        syncProtboxSegments(id, prot, element, element.x(), element.y(), element.width(), element.height());
                    }} else {{
                        element.stroke({{ color: proteinOutlineColor(prot), width: appearanceOutlineWidth('protein_outline_width', protOutlineWidth) }});
                    }}
                    const width = activeAppearance && activeAppearance.protein_outline_width;
                    if (width !== undefined && element.attr('stroke') !== 'none') element.attr('stroke-width', width);
                    if (width !== undefined) draw.find(`[data-protbox-id="${{id}}"]`).forEach(part => {{
                        if (part.attr('data-type') === 'prot-box-outline') part.attr('stroke-width', width);
                    }});
                }} else if (type === 'ptm-shape') {{
                    const parsed = parsePtmElementId(id);
                    let ptm = null;
                    if (parsed && parsed.uniprot && parsed.ptmKey) {{
                        const prot = proteinData[parsed.uniprot] || {{}};
                        ptm = (prot.PTMs && prot.PTMs[parsed.ptmKey]) ? prot.PTMs[parsed.ptmKey] : null;
                    }}
                    if (temporalModeEnabled()) {{
                        syncPtmShapeSegments(selectedProtboxId, id, ptm, element);
                    }} else {{
                        element.stroke({{ color: entityOutlineColor(ptm), width: appearanceOutlineWidth('ptm_outline_width', ptmOutlineWidth) }});
                    }}
                    const width = activeAppearance && activeAppearance.ptm_outline_width;
                    if (width !== undefined && element.attr('stroke') !== 'none') element.attr('stroke-width', width);
                    if (width !== undefined) draw.find(`[data-ptm-shape-id="${{id}}"]`).forEach(part => {{
                        if (part.attr('data-type') === 'ptm-shape-outline') part.attr('stroke-width', width);
                    }});
                }} else {{
                    element.stroke({{ color: 'black', width: 1 }});
                }}
                if ((type === 'arrow' || type === 'arrow-start' || type === 'arrow-end' || type === 'arrow-mid') && id) {{
                    const arrowId = type === 'arrow' ? id : id.replace(/_(start|end|mid)$/, '');
                    hideRelatedHandles(arrowId);
                    const arrow = getArrowById(arrowId);
                    if (arrow) {{
                        if (arrow.protbox_id_1 && arrow.protbox_id_1_side) updateArrowPositions(arrow.protbox_id_1, arrow.protbox_id_1_side);
                        if (arrow.protbox_id_2 && arrow.protbox_id_2_side) updateArrowPositions(arrow.protbox_id_2, arrow.protbox_id_2_side);
                    }}
                }}
                if (type === 'prot-box' && id) {{
                    const selectedGroup = elementGroups[id];
                    if (selectedGroup) {{
                        selectedGroup.forEach(el => (el.element.attr('data-type').startsWith('handle-') || el.element.attr('data-type') === 'ptm-snap-circle') && el.element.hide());
                    }}
                }}
            }};
            const deselectElement = () => {{
                selectionMap.forEach(entry => clearSelectionStyles(entry));
                selectionMap.clear();
                primarySelectionKey = null;
                Object.values(elementGroups).forEach(group => group.forEach(el => el.element.attr('data-type').startsWith('handle-') && el.element.hide()));
                Object.keys(textHandleGroups || {{}}).forEach(id => toggleTextHandles(id, false));
                selectedElement = selectedType = selectedId = selectedProtboxId = selectedVisual = null;
                updateGroupSelectionDisplay();
            }};
            const selectElement = (element, type, id, protboxId = null, options = {{}}) => {{
                let targetType = type;
                let targetId = id;
                if (type !== 'group' && !activeGroupEditId && !(bookmarkKey === 'ks' && type === 'prot-box')) {{
                    const gs = groupsForEntry(type, id);
                    if (gs && gs.size) {{
                        targetId = resolveRootGroup(Array.from(gs)[0]);
                        targetType = 'group';
                    }}
                }}
                const key = selectionKey(targetType, targetId);
                const additive = options.additive === true;
                const toggle = options.toggle === true;
                const alreadySelected = selectionMap.has(key);
                if (toggle && selectionMap.has(key)) {{
                    clearSelectionStyles(selectionMap.get(key));
                    selectionMap.delete(key);
                    if (primarySelectionKey === key) {{
                        primarySelectionKey = selectionMap.size ? Array.from(selectionMap.keys()).pop() : null;
                        const newPrimary = primarySelectionKey ? selectionMap.get(primarySelectionKey) : null;
                        if (newPrimary) {{
                            applySelectionStyles(newPrimary, true);
                            selectedElement = newPrimary.element;
                            selectedType = newPrimary.type;
                            selectedId = newPrimary.id;
                            selectedProtboxId = newPrimary.protboxId || null;
                            selectedVisual = newPrimary.visual || null;
                        }} else {{
                            selectedElement = selectedType = selectedId = selectedProtboxId = selectedVisual = null;
                        }}
                    }}
                    if (!selectionMap.size) {{
                        Object.values(elementGroups).forEach(group => group.forEach(el => el.element.attr('data-type').startsWith('handle-') && el.element.hide()));
                    }}
                    updateGroupSelectionDisplay();
                    return;
                }}
                if (!additive) {{
                    // Preserve existing multi-selection if clicking one of the selected items
                    if (alreadySelected && selectionMap.size > 1) {{
                        primarySelectionKey = key;
                        const current = selectionMap.get(key);
                        if (current) {{
                            applySelectionStyles(current, true);
                            selectedElement = current.element;
                            selectedType = current.type;
                            selectedId = current.id;
                            selectedProtboxId = current.protboxId || null;
                            selectedVisual = current.visual || null;
                            updateGroupSelectionDisplay();
                            return;
                        }}
                    }}
                    deselectElement();
                }}
                const entry = {{ element, type: targetType, id: targetId, protboxId: protboxId || null, visual: null }};
                selectionMap.set(key, entry);
                primarySelectionKey = key;
                selectedElement = element;
                selectedType = targetType;
                selectedId = targetId;
                selectedProtboxId = protboxId || (type === 'prot-box' ? id : (type.startsWith('ptm-') ? protboxId : null));
                selectedVisual = null;
                if (!additive && selectionMap.size > 1) {{
                    applySelectionStyles(entry, true);
                    selectedVisual = entry.visual || selectedVisual;
                    updateGroupSelectionDisplay();
                    return;
                }}
                if (activeGroupEditId && !isEntryInsideActiveGroup(entry)) {{
                    exitGroupEditMode();
                }}
                applySelectionStyles(entry, true);
                selectedVisual = entry.visual || selectedVisual;
                updateGroupSelectionDisplay();
            }};
            const ensureGroupEditIndicator = () => {{
                if (groupEditIndicator) return groupEditIndicator;
                groupEditIndicator = document.createElement('div');
                groupEditIndicator.style.position = 'absolute';
                groupEditIndicator.style.left = '10px';
                groupEditIndicator.style.top = '10px';
                groupEditIndicator.style.padding = '6px 10px';
                groupEditIndicator.style.background = 'rgba(44, 123, 229, 0.85)';
                groupEditIndicator.style.color = '#fff';
                groupEditIndicator.style.fontSize = '12px';
                groupEditIndicator.style.borderRadius = '4px';
                groupEditIndicator.style.boxShadow = '0 2px 6px rgba(0,0,0,0.2)';
                groupEditIndicator.style.zIndex = '1200';
                groupEditIndicator.style.display = 'none';
                container.appendChild(groupEditIndicator);
                return groupEditIndicator;
            }};
            const renderGroupEditIndicator = () => {{
                if (!groupEditIndicator) return;
                if (activeGroupEditId) {{
                    groupEditIndicator.textContent = `Group Edit Mode (${{
                        activeGroupEditId
                    }}) – press Esc to exit`;
                    groupEditIndicator.style.display = 'block';
                }} else {{
                    groupEditIndicator.style.display = 'none';
                }}
            }};
            function normalizeGroupEntry(raw) {{
                if (!raw || typeof raw !== 'object') return null;
                const normalized = Object.assign({{}}, raw);
                normalized.group_id = normalized.group_id || normalized.id || `${{++groupCounter}}`;
                const normalizeMemberId = (mtype, mid) => {{
                    if (mid === undefined || mid === null) return mid;
                    const text = String(mid);
                    if (mtype === 'compound') {{
                        return text.startsWith('compound_') ? text : `compound_${{text}}`;
                    }}
                    if (mtype === 'text-box') {{
                        return text.startsWith('text_') ? text : `text_${{text}}`;
                    }}
                    return mid;
                }};
                const members = Array.isArray(normalized.members) ? normalized.members.filter(Boolean).map(m => {{
                    if (typeof m === 'string' || typeof m === 'number') {{
                        return {{ type: 'prot-box', id: m }};
                    }}
                    const mtype = m.type || (m.group_id ? 'group' : 'prot-box');
                    const mid = m.id || m.protbox_id || m.group_id;
                    const fixedId = normalizeMemberId(mtype, mid);
                    return {{ type: mtype, id: fixedId }};
                }}) : [];
                if (!members.length && Array.isArray(normalized.protbox_ids)) {{
                    normalized.protbox_ids.forEach(pid => members.push({{ type: 'prot-box', id: pid }}));
                }}
                normalized.members = members;
                const numericId = Number(normalized.group_id);
                if (Number.isFinite(numericId)) {{
                    groupCounter = Math.max(groupCounter, numericId);
                }}
                const flat = new Set();
                members.forEach(m => {{
                    if (!m) return;
                    if (m.type === 'prot-box' && m.id !== undefined && m.id !== null) {{
                        const pid = normalizeProtboxId(m.id);
                        if (pid) flat.add(pid);
                    }}
                }});
                normalized.protbox_ids = Array.from(flat);
                return normalized;
            }}
function rebuildGroupIndexes() {{
                groupMembership = {{}};
                groupMembershipAll = {{}};
                groupParents = {{}};
                Object.values(groupMap).forEach(g => {{
                    (g.members || []).forEach(m => {{
                        if (!m) return;
                        const mid = m.id;
                        const mtype = m.type;
                        const keyAll = entryKey(mtype, mid);
                        if (keyAll) {{
                            groupMembershipAll[keyAll] = groupMembershipAll[keyAll] || new Set();
                            groupMembershipAll[keyAll].add(g.group_id);
                        }}
                        if (m.type === 'prot-box') {{
                            const pid = normalizeProtboxId(m.id);
                            if (!pid) return;
                            groupMembership[pid] = groupMembership[pid] || new Set();
                            groupMembership[pid].add(g.group_id);
                        }} else if (m.type === 'group') {{
                            const gid = `${{m.id}}`;
                            groupParents[gid] = groupParents[gid] || new Set();
                            groupParents[gid].add(g.group_id);
                        }}
                    }});
                }});
            }}
            function collectProtboxesForGroup(groupId, visited = new Set()) {{
                const gid = `${{groupId}}`;
                if (visited.has(gid)) return [];
                visited.add(gid);
                const group = groupMap[gid];
                if (!group) return [];
                const acc = new Set();
                (group.members || []).forEach(m => {{
                    if (!m) return;
                    if (m.type === 'prot-box') {{
                        const pid = normalizeProtboxId(m.id);
                        if (pid) acc.add(pid);
                    }} else if (m.type === 'group') {{
                        collectProtboxesForGroup(m.id, visited).forEach(pid => acc.add(pid));
                    }}
                }});
                return Array.from(acc);
            }}
            function collectMembersForGroup(groupId, visited = new Set()) {{
                const gid = `${{groupId}}`;
                if (visited.has(gid)) return [];
                visited.add(gid);
                const group = groupMap[gid];
                if (!group) return [];
                const acc = [];
                (group.members || []).forEach(m => {{
                    if (!m) return;
                    if (m.type === 'group') {{
                        collectMembersForGroup(m.id, visited).forEach(x => acc.push(x));
                    }} else {{
                        acc.push({{ type: m.type, id: m.id }});
                    }}
                }});
                return acc;
            }}
            function translateArrowByDelta(arrowId, deltaX, deltaY) {{
                const arrowData = getArrowById(arrowId);
                if (!arrowData) return;
                arrowData.x1 = Number(arrowData.x1 || 0) + deltaX;
                arrowData.y1 = Number(arrowData.y1 || 0) + deltaY;
                arrowData.x2 = Number(arrowData.x2 || 0) + deltaX;
                arrowData.y2 = Number(arrowData.y2 || 0) + deltaY;
                if (isArrowBent(arrowData)) {{
                    const cp = ensureArrowControlState(arrowData);
                    arrowData.control_points = [{{
                        x: Number(cp?.x || 0) + deltaX,
                        y: Number(cp?.y || 0) + deltaY,
                    }}];
                }}
                refreshArrowGeometry(arrowId);
                updateAttachedArrows(arrowId, 'start');
                updateAttachedArrows(arrowId, 'end');
            }}
            function isProtboxInGroup(protboxId, groupId, visited = new Set()) {{
                const gid = `${{groupId}}`;
                if (visited.has(gid)) return false;
                visited.add(gid);
                const group = groupMap[gid];
                if (!group) return false;
                const pidNorm = normalizeProtboxId(protboxId);
                return (group.members || []).some(m => {{
                    if (!m) return false;
                    if (m.type === 'prot-box') {{
                        return normalizeProtboxId(m.id) === pidNorm;
                    }}
                    if (m.type === 'group') {{
                        return isProtboxInGroup(pidNorm, m.id, visited);
                    }}
                    return false;
                }});
            }}
            function computeBoundsForMembers(members) {{
                if (!members || !members.length) return null;
                let minX = Infinity, minY = Infinity, maxX = -Infinity, maxY = -Infinity;
                members.forEach(m => {{
                    if (!m) return;
                    if (m.type === 'prot-box') {{
                        const pid = normalizeProtboxId(m.id);
                        const pb = pid ? protboxMap[pid] : null;
                        if (!pb) return;
                        minX = Math.min(minX, pb.x || 0);
                        minY = Math.min(minY, pb.y || 0);
                        maxX = Math.max(maxX, (pb.x || 0) + (pb.width || 0));
                        maxY = Math.max(maxY, (pb.y || 0) + (pb.height || 0));
                    }} else if (m.type === 'text-box' || m.type === 'compound' || m.type === 'figure-key') {{
                        const el = draw.findOne(`[data-id="${{m.id}}"]`);
                        if (!el) return;
                        const bbox = el.bbox();
                        minX = Math.min(minX, bbox.x);
                        minY = Math.min(minY, bbox.y);
                        maxX = Math.max(maxX, bbox.x2);
                        maxY = Math.max(maxY, bbox.y2);
                    }} else if (m.type === 'arrow') {{
                        const line = draw.findOne(`[data-id="${{m.id}}"]`);
                        if (!line) return;
                        const x1 = parseFloat(line.attr('x1') || 0), y1 = parseFloat(line.attr('y1') || 0);
                        const x2 = parseFloat(line.attr('x2') || 0), y2 = parseFloat(line.attr('y2') || 0);
                        minX = Math.min(minX, x1, x2);
                        minY = Math.min(minY, y1, y2);
                        maxX = Math.max(maxX, x1, x2);
                        maxY = Math.max(maxY, y1, y2);
                    }}
                }});
                if (!Number.isFinite(minX) || !Number.isFinite(minY) || !Number.isFinite(maxX) || !Number.isFinite(maxY)) return null;
                return {{
                    x: minX,
                    y: minY,
                    width: (maxX - minX),
                    height: (maxY - minY)
                }};
            }}
            function computeGroupBounds(groupId, padding = 8) {{
                const members = collectMembersForGroup(groupId);
                const base = computeBoundsForMembers(members);
                if (!base) return null;
                return {{
                    x: base.x - padding,
                    y: base.y - padding,
                    width: base.width + padding * 2,
                    height: base.height + padding * 2
                }};
            }}
            function computeGroupBackgroundBounds(groupId, padding = 10, anchorId = null) {{
                const membersAll = collectMembersForGroup(groupId);
                if (!membersAll.length) return null;
                let members = membersAll;
                if (anchorId) {{
                    const anchorNorm = normalizeProtboxId(anchorId);
                    members = membersAll.filter(m => !(m.type === 'prot-box' && normalizeProtboxId(m.id) === anchorNorm));
                }}
                let base = computeBoundsForMembers(members);
                if (!base) base = computeBoundsForMembers(membersAll);
                if (!base) return null;
                let left = base.x - padding;
                let right = base.x + base.width + padding;
                let top = base.y - padding;
                let bottom = base.y + base.height + padding;
                if (anchorId) {{
                    const anchorNorm = normalizeProtboxId(anchorId);
                    const pb = anchorNorm ? protboxMap[anchorNorm] : null;
                    if (pb) {{
                        const cx = (pb.x || 0) + (pb.width || 0) / 2;
                        const cy = (pb.y || 0) + (pb.height || 0) / 2;
                        const distLeft = Math.abs(cx - left);
                        const distRight = Math.abs(right - cx);
                        const distTop = Math.abs(cy - top);
                        const distBottom = Math.abs(bottom - cy);
                        const minDist = Math.min(distLeft, distRight, distTop, distBottom);
                        const inside = cx >= left && cx <= right && cy >= top && cy <= bottom;
                        if (!inside || minDist <= padding) {{
                            if (minDist === distLeft) left = cx;
                            else if (minDist === distRight) right = cx;
                            else if (minDist === distTop) top = cy;
                            else bottom = cy;
                        }}
                    }}
                }}
                return {{
                    x: left,
                    y: top,
                    width: right - left,
                    height: bottom - top
                }};
            }}
            function ensureGroupBackground(groupId) {{
                if (groupBackgrounds[groupId]) return groupBackgrounds[groupId];
                const box = groupBackgroundLayer.rect(10, 10)
                    .fill('#e0e0e0')
                    .stroke({{ color: '#888', width: 1 }})
                    .attr({{ 'data-type': 'group-background', 'data-group-id': groupId }});
                box.node.style.pointerEvents = 'none';
                groupBackgrounds[groupId] = {{ box }};
                return groupBackgrounds[groupId];
            }}
            function ensureGroupVisual(groupId) {{
                if (groupVisuals[groupId]) return groupVisuals[groupId];
                const box = groupOverlay.rect(10, 10)
                    .fill('none')
                    .stroke({{ color: '#666', width: 1, dasharray: '5,5' }})
                    .attr({{ 'data-type': 'group-box', 'data-group-id': groupId, 'pointer-events': 'visibleStroke' }})
                    .hide();
                const hit = groupOverlay.rect(10, 10).fill({{ color: '#fff', opacity: 0.001 }}).stroke({{ color: 'transparent', width: 0 }}).attr({{ 'data-type': 'group-hit', 'data-group-id': groupId }}).hide();
                const label = groupOverlay.text('Group Edit').font({{ size: 10, family: 'Arial', anchor: 'start' }}).fill('#2c7be5').attr({{ 'data-type': 'group-label', 'data-group-id': groupId }}).hide();
                box.node.addEventListener('dblclick', evt => {{
                    evt.preventDefault();
                    evt.stopPropagation();
                    selectElement(box, 'group', groupId, null);
                    enterGroupEditMode(groupId);
                }});
                box.node.addEventListener('mousedown', evt => evt.stopPropagation());
                box.node.addEventListener('click', evt => evt.stopPropagation());
                makeDraggable(box, 'group', groupId);
                hit.node.addEventListener('dblclick', evt => {{
                    evt.preventDefault();
                    evt.stopPropagation();
                    selectElement(hit, 'group', groupId, null);
                    enterGroupEditMode(groupId);
                }});
                hit.node.addEventListener('mousedown', evt => evt.stopPropagation());
                hit.node.addEventListener('click', evt => evt.stopPropagation());
                const refreshHitTooltip = (evt) => {{
                    if (!updateTooltipFromEvent(evt)) {{
                        tooltip.style.display = 'none';
                        clearTooltipContent();
                    }}
                }};
                hit.node.addEventListener('mouseenter', refreshHitTooltip);
                hit.node.addEventListener('mousemove', refreshHitTooltip);
                hit.node.addEventListener('mouseleave', () => {{
                    tooltip.style.display = 'none';
                    clearTooltipContent();
                }});
                makeDraggable(hit, 'group', groupId);
                groupVisuals[groupId] = {{ box, hit, label }};
                return groupVisuals[groupId];
            }}
            function refreshGroupVisual(groupId) {{
                const group = groupMap[groupId] || {{}};
                const bounds = computeGroupBounds(groupId);
                const vis = ensureGroupVisual(groupId);
                const showBackground = !!group.show_box;
                if (showBackground) {{
                    const padRaw = Number(group.box_padding);
                    const pad = Number.isFinite(padRaw) ? padRaw : 10;
                    const radiusRaw = Number(group.box_radius);
                    const radius = Number.isFinite(radiusRaw) ? radiusRaw : 8;
                    const bgBounds = computeGroupBackgroundBounds(groupId, pad, group.anchor_member);
                    const bg = ensureGroupBackground(groupId);
                    if (!bgBounds) {{
                        bg.box.hide();
                    }} else {{
                        bg.box.width(bgBounds.width).height(bgBounds.height).move(bgBounds.x, bgBounds.y);
                        bg.box.radius(radius);
                        bg.box.show();
                    }}
                }} else if (groupBackgrounds[groupId]) {{
                    groupBackgrounds[groupId].box.hide();
                }}
                if (!bounds) {{
                    vis.box.hide();
                    vis.hit.hide();
                    vis.label.hide();
                    return;
                }}
                vis.box.width(bounds.width).height(bounds.height).move(bounds.x, bounds.y);
                vis.hit.width(bounds.width).height(bounds.height).move(bounds.x, bounds.y);
                vis.label.move(bounds.x + 4, bounds.y - 10);
            }}
            document.addEventListener('dblclick', (e) => {{
                if (!activeGroupEditId) return;
                if (!isBackgroundTarget(e.target)) return;
                exitGroupEditMode();
            }});
            function groupHasSelectedMember(groupId) {{
                let hasSelected = false;
                selectionMap.forEach(entry => {{
                    if (hasSelected || !entry) return;
                    if (entry.type === 'group') {{
                        if (`${{entry.id}}` === `${{groupId}}`) {{
                            hasSelected = true;
                        }}
                        return;
                    }}
                    const pbId = entry.type === 'prot-box' ? entry.id : entry.protboxId;
                    if (pbId && isProtboxInGroup(pbId, groupId)) {{
                        hasSelected = true;
                    }}
                }});
                return hasSelected;
            }}
            function updateGroupSelectionDisplay() {{
                Object.keys(groupMap).forEach(gid => {{
                    const vis = ensureGroupVisual(gid);
                    const isSelected = selectionMap.has(selectionKey('group', gid));
                    const isEdit = activeGroupEditId === gid;
                    const show = isSelected || groupHasSelectedMember(gid) || isEdit;
                    if (!show) {{
                        vis.box.hide();
                        vis.hit.show();
                        vis.hit.attr('pointer-events', 'all');
                        vis.label.hide();
                        return;
                    }}
                    vis.box.show();
                    vis.hit.show();
                    if (isEdit) {{
                        vis.box.stroke({{ color: '#2c7be5', width: 1.5, dasharray: '4,2' }});
                        vis.hit.attr('pointer-events', 'none');
                        vis.label.text('Group Edit Mode').show();
                    }} else {{
                        vis.box.stroke({{ color: isSelected ? 'red' : '#666', width: 1, dasharray: '5,5' }});
                        vis.hit.attr('pointer-events', 'all');
                        vis.label.hide();
                    }}
                }});
                renderGroupEditIndicator();
                emitSelectionState();
            }}
            function refreshGroupsForProtbox(protboxId) {{
                const pid = normalizeProtboxId(protboxId);
                const queued = pid && groupMembership[pid] ? Array.from(groupMembership[pid]) : [];
                const visited = new Set();
                while (queued.length) {{
                    const gid = queued.pop();
                    if (!gid || visited.has(gid)) continue;
                    visited.add(gid);
                    refreshGroupVisual(gid);
                    if (groupParents[gid]) {{
                        groupParents[gid].forEach(parent => queued.push(parent));
                    }}
                }}
                updateGroupSelectionDisplay();
            }}
            function syncGroupsToServer() {{
                const payload = Object.values(groupMap).map(g => {{
                    const protIds = collectProtboxesForGroup(g.group_id);
                    return {{
                        group_id: g.group_id,
                        members: g.members || [],
                        protbox_ids: protIds,
                        show_box: g.show_box || false,
                        box_padding: g.box_padding,
                        box_radius: g.box_radius,
                        anchor_member: g.anchor_member
                    }};
                }});
                Shiny?.setInputValue('groups_changed', {{ groups: payload, timestamp: Date.now() }}, {{ priority: 'event' }});
            }}
            function initializeGroupState() {{
                Object.keys(groupVisuals).forEach(k => {{
                    const vis = groupVisuals[k];
                    try {{ vis.box.remove(); vis.hit.remove(); vis.label?.remove(); }} catch (err) {{}}
                    delete groupVisuals[k];
                }});
                Object.keys(groupBackgrounds).forEach(k => {{
                    const vis = groupBackgrounds[k];
                    try {{ vis.box.remove(); }} catch (err) {{}}
                    delete groupBackgrounds[k];
                }});
                Object.keys(groupMap).forEach(k => delete groupMap[k]);
                groupCounter = 0;
                if (Array.isArray(groups)) {{
                    groups.forEach(raw => {{
                        const norm = normalizeGroupEntry(raw);
                        if (norm) {{
                            groupMap[norm.group_id] = norm;
                        }}
                    }});
                }}
                Object.keys(groupMap).forEach(gid => {{
                    groupMap[gid].protbox_ids = collectProtboxesForGroup(gid);
                    const hasMembers = Array.isArray(groupMap[gid].members) && groupMap[gid].members.length;
                    if (!groupMap[gid].protbox_ids.length && !hasMembers) {{
                        delete groupMap[gid];
                    }}
                }});
                if (Array.isArray(groups)) {{
                    groups.length = 0;
                    Object.values(groupMap).forEach(g => groups.push(g));
                }}
                rebuildGroupIndexes();
                Object.keys(groupMap).forEach(gid => refreshGroupVisual(gid));
                updateGroupSelectionDisplay();
            }}
            function createGroupFromSelection() {{
                const members = [];
                const seen = new Set();
                selectionMap.forEach(entry => {{
                    if (!entry) return;
                    if (entry.type === 'prot-box') {{
                        const pid = normalizeProtboxId(entry.id);
                        if (!pid || seen.has('pb:' + pid)) return;
                        seen.add('pb:' + pid);
                        members.push({{ type: 'prot-box', id: pid }});
                    }} else if (entry.type === 'group') {{
                        const gid = `${{entry.id}}`;
                        if (seen.has('g:' + gid)) return;
                        seen.add('g:' + gid);
                        members.push({{ type: 'group', id: gid }});
                    }} else if (entry.type === 'arrow' || entry.type === 'text-box' || entry.type === 'compound' || entry.type === 'figure-key') {{
                        const key = entryKey(entry.type, entry.id);
                        if (seen.has(key)) return;
                        seen.add(key);
                        members.push({{ type: entry.type, id: entry.id }});
                    }}
                }});
                if (members.length < 2) return;
                const newId = `${{++groupCounter}}`;
                const protIds = new Set();
                members.forEach(m => {{
                    if (m.type === 'prot-box') {{
                        const pid = normalizeProtboxId(m.id);
                        if (pid) protIds.add(pid);
                    }} else if (m.type === 'group') {{
                        collectProtboxesForGroup(m.id).forEach(pid => protIds.add(pid));
                    }}
                }});
                const newGroup = {{ group_id: newId, members, protbox_ids: Array.from(protIds) }};
                groups?.push(newGroup);
                groupMap[newId] = newGroup;
                rebuildGroupIndexes();
                refreshGroupVisual(newId);
                updateGroupSelectionDisplay();
                syncGroupsToServer();
                if (mkHistory) {{
                    const entry = {{
                        kind: 'group-create',
                        snapshot: cloneData(newGroup)
                    }};
                    entry.handlers = {{
                        undo: () => mkHistory.runWithoutRecording(() => {{
                            ungroupGroup(newId, {{ suppressHistory: true }});
                        }}),
                        redo: () => mkHistory.runWithoutRecording(() => {{
                            const snapshot = cloneData(entry.snapshot);
                            if (!snapshot) return;
                            groups?.push(snapshot);
                            groupMap[newId] = snapshot;
                            rebuildGroupIndexes();
                            refreshGroupVisual(newId);
                            updateGroupSelectionDisplay();
                            syncGroupsToServer();
                        }})
                    }};
                    mkHistory.recordAction(entry);
                }}
                deselectElement();
                const vis = ensureGroupVisual(newId);
                selectElement(vis.hit || vis.box, 'group', newId, null);
            }}
            function ungroupGroup(groupId, options = {{}}) {{
                const gid = `${{groupId}}`;
                if (!groupMap[gid]) return;
                const snapshot = cloneData(groupMap[gid]);
                delete groupMap[gid];
                if (Array.isArray(groups)) {{
                    for (let i = groups.length - 1; i >= 0; i--) {{
                        if (`${{groups[i]?.group_id}}` === gid) {{
                            groups.splice(i, 1);
                        }} else if (Array.isArray(groups[i]?.members)) {{
                            groups[i].members = groups[i].members.filter(m => !(m && m.type === 'group' && `${{m.id}}` === gid));
                        }}
                    }}
                }}
                const vis = groupVisuals[gid];
                if (vis) {{
                    try {{ vis.box.remove(); vis.hit.remove(); vis.label?.remove(); }} catch (err) {{}}
                    delete groupVisuals[gid];
                }}
                const bg = groupBackgrounds[gid];
                if (bg) {{
                    try {{ bg.box.remove(); }} catch (err) {{}}
                    delete groupBackgrounds[gid];
                }}
                if (activeGroupEditId === gid) {{
                    activeGroupEditId = null;
                }}
                rebuildGroupIndexes();
                Object.keys(groupMap).forEach(id => refreshGroupVisual(id));
                updateGroupSelectionDisplay();
                syncGroupsToServer();
                deselectElement();
                if (mkHistory && options.suppressHistory !== true && snapshot) {{
                    const entry = {{
                        kind: 'group-delete',
                        snapshot
                    }};
                    entry.handlers = {{
                        undo: () => mkHistory.runWithoutRecording(() => {{
                            const restored = cloneData(entry.snapshot);
                            if (!restored) return;
                            groups?.push(restored);
                            groupMap[gid] = restored;
                            rebuildGroupIndexes();
                            refreshGroupVisual(gid);
                            updateGroupSelectionDisplay();
                            syncGroupsToServer();
                        }}),
                        redo: () => mkHistory.runWithoutRecording(() => {{
                            ungroupGroup(gid, {{ suppressHistory: true }});
                        }})
                    }};
                    mkHistory.recordAction(entry);
                }}
            }}
            function adjustGroupStacking(groupId, direction = 'front') {{
                const ids = collectProtboxesForGroup(groupId);
                ids.forEach(pid => {{
                    const rect = draw.findOne(`[data-id="${{pid}}"]`);
                    const entries = elementGroups[pid] || [];
                    entries.forEach(ent => {{
                        if (typeof ent.element?.[direction] === 'function') {{
                            ent.element[direction]();
                        }}
                    }});
                    if (rect && typeof rect[direction] === 'function') rect[direction]();
                }});
                const vis = groupVisuals[groupId];
                if (vis) {{
                    ['box', 'hit', 'label'].forEach(key => {{
                        const el = vis[key];
                        if (el && typeof el[direction] === 'function') el[direction]();
                    }});
                }}
            }}
            function moveGroupMembers(groupId, deltaX, deltaY, options = {{}}) {{
                const members = collectMembersForGroup(groupId);
                const visitedHandles = new Set();
                members.forEach(m => {{
                    if (!m) return;
                    if (m.type === 'prot-box') {{
                        const pid = normalizeProtboxId(m.id);
                        const rect = draw.findOne(`[data-id="${{pid}}"]`);
                        const delta = translateProtbox(pid, deltaX, deltaY, {{ rect, skipRectMove: false }}, visitedHandles) || {{ dx: deltaX, dy: deltaY }};
                        propagateLinkedMove(pid, delta.dx, delta.dy, new Set([pid]), visitedHandles);
                        if (options.snap !== false && shouldUseProtboxSnap(pid)) {{
                            maybeSnapProtbox(pid, rect);
                        }}
                    }} else if (m.type === 'text-box') {{
                        const tb = findTextBlockByDomId(m.id);
                        if (tb) {{
                            tb.x = toCoordinateNumber((tb.x || 0) + deltaX, 0);
                            tb.y = toCoordinateNumber((tb.y || 0) + deltaY, 0);
                            applyTextBoxLayout(m.id, tb);
                            Shiny?.setInputValue('element_moved', {{ type: 'text-box', id: m.id, x: tb.x, y: tb.y, width: tb.width, height: tb.height }}, {{ priority: 'event' }});
                        }} else {{
                            const grp = draw.findOne(`[data-id="${{m.id}}"]`);
                            if (grp) grp.dmove(deltaX, deltaY);
                        }}
                        positionTextHandles(m.id);
                    }} else if (m.type === 'compound' || m.type === 'figure-key') {{
                        const grp = draw.findOne(`[data-id="${{m.id}}"]`);
                        if (grp) grp.dmove(deltaX, deltaY);
                    }} else if (m.type === 'arrow') {{
                        translateArrowByDelta(m.id, deltaX, deltaY);
                    }}
                }});
                collectProtboxesForGroup(groupId).forEach(pid => refreshGroupsForProtbox(pid));
            }}
            function resolveGroupingMeta(target) {{
                let node = target;
                while (node && node !== draw.node) {{
                    if (node.getAttribute) {{
                        const dtype = node.getAttribute('data-type');
                        const gid = node.getAttribute('data-group-id');
                        const did = node.getAttribute('data-id');
                        const arrowOwner = node.getAttribute('data-arrow-id');
                        if (dtype === 'group-box' || dtype === 'group-hit') {{
                            return {{ type: 'group', id: gid }};
                        }}
                        if (dtype === 'prot-box') {{
                            return {{ type: 'prot-box', id: did }};
                        }}
                        if (dtype === 'text-box') {{
                            return {{ type: 'text-box', id: did }};
                        }}
                        if (dtype === 'compound') {{
                            return {{ type: 'compound', id: did }};
                        }}
                        if (dtype === 'figure-key') {{
                            return {{ type: 'figure-key', id: did }};
                        }}
                        if (dtype === 'arrow' || dtype === 'arrow-hitbox' || dtype === 'arrow-head') {{
                            const aid = arrowOwner || did;
                            if (aid) {{
                                return {{ type: 'arrow', id: aid }};
                            }}
                        }}
                        if (dtype === 'arrow-start' || dtype === 'arrow-end' || dtype === 'arrow-mid') {{
                            const aid = (arrowOwner || did || '').replace(/_(start|end|mid)$/, '');
                            if (aid) {{
                                return {{ type: 'arrow', id: aid }};
                            }}
                        }}
                        if (dtype === 'ptm-shape' || dtype === 'ptm-label' || dtype === 'ptm-symbol') {{
                            return {{ type: dtype, id: did, protboxId: node.getAttribute('data-protbox-id') }};
                        }}
                    }}
                    node = node.parentNode;
                }}
                return null;
            }}
            function showGroupingMenu(evt, options) {{
                const existing = document.querySelector('.group-context-menu');
                if (existing) existing.remove();
                const menu = document.createElement('div');
                menu.className = 'group-context-menu';
                menu.style.position = 'absolute';
                const pos = toContainerPosition(evt);
                menu.style.left = `${{pos.x + menuOffsetX}}px`;
                menu.style.top = `${{pos.y + menuOffsetY}}px`;
                menu.style.background = '#fff';
                menu.style.border = '1px solid #ccc';
                menu.style.boxShadow = '0 2px 8px rgba(0,0,0,0.15)';
                menu.style.padding = '2px 0';
                menu.style.minWidth = '120px';
                menu.style.zIndex = '1200';
                const addItem = (label, handler) => {{
                    const item = document.createElement('div');
                    item.textContent = label;
                    item.style.padding = '6px 10px';
                    item.style.cursor = 'pointer';
                    item.addEventListener('mouseenter', () => item.style.backgroundColor = '#eef');
                    item.addEventListener('mouseleave', () => item.style.backgroundColor = 'transparent');
                    item.addEventListener('click', () => {{
                        try {{ handler(); }} catch (err) {{}}
                        menu.remove();
                    }});
                    menu.appendChild(item);
                }};
                if (options.mode === 'create') {{
                    const selProtIds = getSelectedProtboxes();
                    if (selProtIds.length > 1) {{
                        addItem('Add Interactions', () => {{
                            try {{
                                const made = autoConnectSelectedProtboxes();
                                if (!made) console.log && console.log('mk: add interactions produced no arrows');
                            }} catch (err) {{
                                console.warn && console.warn('mk: add interactions failed', err);
                            }}
                        }});
                    }}
                    const selectedProtIds = [];
                    selectionMap.forEach(entry => {{
                        if (entry?.type === 'prot-box') selectedProtIds.push(entry.id);
                    }});
                    const canAddInteraction = selectedProtIds.length === 2;
                    addItem('Group', () => createGroupFromSelection());
                    if (canAddInteraction) {{
                        const liInteraction = document.createElement('div');
                        liInteraction.textContent = 'Add Interaction';
                        liInteraction.style.padding = '6px 10px';
                        liInteraction.style.cursor = 'pointer';
                        liInteraction.style.position = 'relative';
                        const sub = document.createElement('div');
                        sub.style.display = 'none';
                        sub.style.flexDirection = 'column';
                        sub.style.position = 'absolute';
                        sub.style.left = '100%';
                        sub.style.top = '0';
                        sub.style.background = '#fff';
                        sub.style.border = '1px solid #ccc';
                        sub.style.boxShadow = '0 2px 8px rgba(0,0,0,0.15)';
                        ['arrow','inhibition','circle','binding','cleavage','line'].forEach(t => {{
                            const opt = document.createElement('div');
                            opt.textContent = ({{ arrow: 'Arrow', line: 'Line', circle: 'Circle', binding: 'Binding', cleavage: 'Cleavage' }}[t] || 'Inhibitor');
                            opt.style.padding = '6px 10px';
                            opt.style.cursor = 'pointer';
                            opt.addEventListener('mouseenter', () => opt.style.backgroundColor = '#eef');
                            opt.addEventListener('mouseleave', () => opt.style.backgroundColor = 'transparent');
                            opt.addEventListener('click', () => {{
                                const targetId = options?.targetProtboxId || selectedProtIds[0];
                                const otherId = selectedProtIds.find(pid => pid !== targetId) || selectedProtIds[0];
                                createInteractionBetweenProtboxes(targetId, otherId, t);
                                menu.remove();
                            }});
                            sub.appendChild(opt);
                        }});
                        liInteraction.addEventListener('mouseenter', () => {{
                            liInteraction.style.backgroundColor = '#eef';
                            sub.style.display = 'flex';
                        }});
                        liInteraction.addEventListener('mouseleave', () => {{
                            liInteraction.style.backgroundColor = 'transparent';
                            sub.style.display = 'none';
                        }});
                        liInteraction.appendChild(sub);
                        menu.appendChild(liInteraction);
                    }}
                }} else if (options.mode === 'group') {{
                    addItem('Ungroup', () => ungroupGroup(options.groupId));
                    addItem('Bring to Front', () => adjustGroupStacking(options.groupId, 'front'));
                    addItem('Send to Back', () => adjustGroupStacking(options.groupId, 'back'));
                }}
                container.appendChild(menu);
                const cleanup = () => menu.remove();
                setTimeout(() => document.addEventListener('click', cleanup, {{ once: true }}), 0);
            }}
            const showArrowMenu = (evt, arrowId) => {{
                const existing = document.querySelector('.context-menu');
                if (existing) existing.remove();
                evt.preventDefault();
                evt.stopPropagation();
                const arrow = getArrowById(arrowId);
                if (!arrow) return;
                const menu = document.createElement('div');
                menu.className = 'context-menu';
                menu.style.position = 'absolute';
                const pos = toContainerPosition(evt);
                menu.style.left = `${{pos.x + menuOffsetX}}px`;
                menu.style.top = `${{pos.y + menuOffsetY}}px`;
                menu.style.background = '#fff';
                menu.style.border = '1px solid #ccc';
                menu.style.boxShadow = '0 2px 8px rgba(0,0,0,0.15)';
                menu.style.padding = '2px 0';
                menu.style.minWidth = '140px';
                menu.style.zIndex = '1200';
                const addItem = (label, handler, disabled = false) => {{
                    const item = document.createElement('div');
                    item.textContent = label;
                    item.style.padding = '4px 8px';
                    item.style.fontSize = '12px';
                    item.style.cursor = disabled ? 'default' : 'pointer';
                    item.style.color = disabled ? '#999' : '#000';
                    if (!disabled) {{
                        item.addEventListener('mouseenter', () => item.style.backgroundColor = '#eef');
                        item.addEventListener('mouseleave', () => item.style.backgroundColor = 'transparent');
                        item.addEventListener('click', () => {{
                            try {{ handler(); }} catch (err) {{}}
                            menu.remove();
                        }});
                    }}
                    menu.appendChild(item);
                }};
                const flipArrow = () => {{
                    const swapFields = (obj, a, b) => {{ const tmp = obj[a]; obj[a] = obj[b]; obj[b] = tmp; }};
                    swapFields(arrow, 'x1', 'x2');
                    swapFields(arrow, 'y1', 'y2');
                    swapFields(arrow, 'protbox_id_1', 'protbox_id_2');
                    swapFields(arrow, 'protbox_id_1_side', 'protbox_id_2_side');
                    swapFields(arrow, 'attached_arrow_1', 'attached_arrow_2');
                    swapFields(arrow, 'attached_end_1', 'attached_end_2');
                    if (isArrowBent(arrow)) {{
                        const midpoint = getArrowMidpoint(arrow);
                        setArrowBentState(arrow, true, midpoint);
                    }}
                    updateArrowVisual(arrowId);
                    rebuildAttachmentsIndex();
                    updateAttachedArrows(arrowId, 'start');
                    updateAttachedArrows(arrowId, 'end');
                }};
                const changeArrowType = (newType) => {{
                    arrow.line = newType;
                    updateArrowVisual(arrowId);
                    translateArrowByDelta(arrowId, 0, 0);
                    rebuildAttachmentsIndex();
                    updateAttachedArrows(arrowId, 'start');
                    updateAttachedArrows(arrowId, 'end');
                }};
                const toggleDash = () => {{
                    arrow.dashed = !arrow.dashed;
                    updateArrowVisual(arrowId);
                }};
                const disconnectArrow = () => {{
                    const line = draw.findOne(`[data-id="${{arrowId}}"]`);
                    const x1 = line ? parseFloat(line.attr('x1') || 0) : toFiniteNumber(arrow.x1) || 0;
                    const y1 = line ? parseFloat(line.attr('y1') || 0) : toFiniteNumber(arrow.y1) || 0;
                    const x2 = line ? parseFloat(line.attr('x2') || 0) : toFiniteNumber(arrow.x2) || 0;
                    const y2 = line ? parseFloat(line.attr('y2') || 0) : toFiniteNumber(arrow.y2) || 0;
                    arrow.x1 = x1; arrow.y1 = y1; arrow.x2 = x2; arrow.y2 = y2;
                    delete arrow.protbox_id_1; delete arrow.protbox_id_1_side;
                    delete arrow.protbox_id_2; delete arrow.protbox_id_2_side;
                    cleanupProtboxAttachmentsForArrow(arrowId);
                    ensureArrowHandle(arrowId, 'start');
                    ensureArrowHandle(arrowId, 'end');
                    refreshArrowGeometry(arrowId);
                    rebuildAttachmentsIndex();
                    updateAttachedArrows(arrowId, 'start');
                    updateAttachedArrows(arrowId, 'end');
                }};
                addItem('Flip Interaction', flipArrow);
                const liType = document.createElement('div');
                liType.textContent = 'Change Type';
                liType.style.padding = '4px 8px';
                liType.style.fontSize = '12px';
                liType.style.cursor = 'pointer';
                liType.style.position = 'relative';
                liType.addEventListener('mouseenter', () => {{
                    liType.style.backgroundColor = '#eef';
                    typeSub.style.display = 'flex';
                }});
                liType.addEventListener('mouseleave', () => {{
                    liType.style.backgroundColor = 'transparent';
                    typeSub.style.display = 'none';
                }});
                const typeSub = document.createElement('div');
                typeSub.style.display = 'none';
                typeSub.style.flexDirection = 'column';
                typeSub.style.position = 'absolute';
                typeSub.style.left = '100%';
                typeSub.style.top = '0';
                typeSub.style.background = '#fff';
                typeSub.style.border = '1px solid #ccc';
                typeSub.style.boxShadow = '0 2px 8px rgba(0,0,0,0.15)';
                typeSub.style.minWidth = '140px';
                typeSub.style.zIndex = '1201';
                ['arrow','line','inhibition','circle','binding','cleavage'].forEach(t => {{
                    const opt = document.createElement('div');
                    opt.textContent = ({{ arrow: 'Arrow', line: 'Line', circle: 'Circle', binding: 'Binding', cleavage: 'Cleavage' }}[t] || 'Inhibitor');
                    opt.style.padding = '4px 8px';
                    opt.style.fontSize = '12px';
                    opt.style.cursor = t === arrow.line ? 'default' : 'pointer';
                    opt.style.color = t === arrow.line ? '#999' : '#000';
                    if (t !== arrow.line) {{
                        opt.addEventListener('mouseenter', () => opt.style.backgroundColor = '#eef');
                        opt.addEventListener('mouseleave', () => opt.style.backgroundColor = 'transparent');
                        opt.addEventListener('click', () => {{ changeArrowType(t); menu.remove(); }});
                    }}
                    typeSub.appendChild(opt);
                }});
                liType.appendChild(typeSub);
                menu.appendChild(liType);
                const liColor = document.createElement('div');
                liColor.textContent = 'Color';
                liColor.style.padding = '4px 8px';
                liColor.style.fontSize = '12px';
                liColor.style.cursor = 'pointer';
                liColor.style.position = 'relative';
                liColor.addEventListener('mouseenter', () => {{
                    liColor.style.backgroundColor = '#eef';
                    colorSub.style.display = 'block';
                }});
                liColor.addEventListener('mouseleave', () => {{
                    liColor.style.backgroundColor = 'transparent';
                    colorSub.style.display = 'none';
                }});
                const colorSub = document.createElement('div');
                colorSub.style.display = 'none';
                colorSub.style.position = 'absolute';
                colorSub.style.left = '100%';
                colorSub.style.top = '0';
                colorSub.style.background = '#fff';
                colorSub.style.border = '1px solid #ccc';
                colorSub.style.boxShadow = '0 2px 8px rgba(0,0,0,0.15)';
                colorSub.style.minWidth = '170px';
                colorSub.style.padding = '6px';
                colorSub.style.zIndex = '1201';
                const colorRow = document.createElement('div');
                colorRow.style.display = 'flex';
                colorRow.style.alignItems = 'center';
                colorRow.style.gap = '6px';
                const currentArrowColor = (() => {{
                    try {{ return SVG.Color.toHex(arrow.color || '#000000'); }} catch (e) {{ return '#000000'; }}
                }})();
                const colorInput = document.createElement('input');
                colorInput.type = 'color';
                colorInput.value = currentArrowColor;
                const hexInput = document.createElement('input');
                hexInput.type = 'text';
                hexInput.value = currentArrowColor;
                hexInput.maxLength = 7;
                hexInput.style.width = '80px';
                const applyArrowColor = (val) => {{
                    arrow.color = val || '#000000';
                    updateArrowVisual(arrowId);
                    Shiny?.setInputValue('element_moved', {{ type: 'arrow', id: arrowId, color: arrow.color }}, {{ priority: 'event' }});
                }};
                const applyHex = () => {{
                    let val = hexInput.value.trim();
                    if (!val.startsWith('#')) val = '#' + val;
                    if (/^#([0-9a-fA-F]{{3}}|[0-9a-fA-F]{{6}})$/.test(val)) {{
                        colorInput.value = val;
                        hexInput.value = val;
                        applyArrowColor(val);
                    }}
                }};
                colorInput.addEventListener('input', () => {{
                    hexInput.value = colorInput.value;
                    applyArrowColor(colorInput.value);
                }});
                hexInput.addEventListener('change', applyHex);
                hexInput.addEventListener('keydown', (e) => {{
                    if (e.key === 'Enter') applyHex();
                }});
                [colorInput, hexInput].forEach(el => el.addEventListener('mousedown', (e) => e.stopPropagation()));
                colorRow.append(colorInput, hexInput);
                colorSub.appendChild(colorRow);
                liColor.appendChild(colorSub);
                menu.appendChild(liColor);
                addItem('Disconnect', disconnectArrow);
                container.appendChild(menu);
                setTimeout(() => document.addEventListener('click', () => menu.remove(), {{ once: true }}), 0);
            }};
            function enterGroupEditMode(groupId) {{
                activeGroupEditId = `${{groupId}}`;
                ensureGroupEditIndicator();
                renderGroupEditIndicator();
                updateGroupSelectionDisplay();
            }}
            function exitGroupEditMode() {{
                if (!activeGroupEditId) return;
                activeGroupEditId = null;
                renderGroupEditIndicator();
                updateGroupSelectionDisplay();
            }}
            const handleWheel = e => {{
                e.preventDefault();
                if (e.ctrlKey) {{
                    const delta = e.deltaY < 0 ? 1.1 : 0.9;
                    const newZoom = zoomLevel * delta;
                    if (newZoom < minZoom || newZoom > maxZoom) return;
                    zoomLevel = newZoom;
                    const rect = getCanvasEl().getBoundingClientRect();
                    const mouseX = (e.clientX - rect.left) / zoomLevel;
                    const mouseY = (e.clientY - rect.top) / zoomLevel;
                    const newWidth = {max_x} / zoomLevel;
                    const newHeight = {max_y} / zoomLevel;
                    viewBox = {{ 
                        x: mouseX - (mouseX - viewBox.x) * (newWidth / viewBox.width),
                        y: mouseY - (mouseY - viewBox.y) * (newHeight / viewBox.height),
                        width: newWidth, 
                        height: newHeight 
                    }};
                    draw.viewbox(viewBox.x, viewBox.y, viewBox.width, viewBox.height);
                }} else {{
                    const panX = e.deltaX;
                    const panY = e.deltaY;
                    viewBox.x += panX / zoomLevel;
                    viewBox.y += panY / zoomLevel;
                    draw.viewbox(viewBox.x, viewBox.y, viewBox.width, viewBox.height);
                }}
            }};
            const startPanning = e => {{
                if (!isBackgroundTarget(e.target)) return;
                if (shouldUseSelectionBoxEvent(e)) {{
                    e.preventDefault();
                    suppressHoverTooltips = true;
                    hideTooltipNow();
                    const pt = draw.point(e.clientX, e.clientY);
                    selectionBoxActive = true;
                    selectionBoxStart = pt;
                    selectionBoxEnd = pt;
                    selectionBoxStartScreen = {{ x: e.clientX, y: e.clientY }};
                    selectionBoxEndScreen = {{ x: e.clientX, y: e.clientY }};
                    if (selectionBoxRect) selectionBoxRect.remove();
                    selectionBoxRect = handleGroup.rect(0, 0).move(pt.x, pt.y).fill({{ color: '#4da3ff', opacity: 0.12 }}).stroke({{ color: '#4da3ff', width: 1, dasharray: '4,2' }});
                    syncCanvasCursor();
                    return;
                }}
                e.preventDefault();
                suppressHoverTooltips = true;
                hideTooltipNow();
                isPanning = true;
                startPanX = e.clientX;
                startPanY = e.clientY;
                startViewBoxX = viewBox.x;
                startViewBoxY = viewBox.y;
                syncCanvasCursor();
            }};
            const pan = e => {{
                if (selectionBoxActive && selectionBoxRect && selectionBoxStart) {{
                    e.preventDefault();
                    const pt = draw.point(e.clientX, e.clientY);
                    selectionBoxEnd = pt;
                    selectionBoxEndScreen = {{ x: e.clientX, y: e.clientY }};
                    const x = Math.min(selectionBoxStart.x, pt.x);
                    const y = Math.min(selectionBoxStart.y, pt.y);
                    const w = Math.abs(pt.x - selectionBoxStart.x);
                    const h = Math.abs(pt.y - selectionBoxStart.y);
                    selectionBoxRect.size(w, h).move(x, y);
                    return;
                }}
                if (!isPanning) return;
                e.preventDefault();
                viewBox.x = startViewBoxX - (e.clientX - startPanX) / zoomLevel;
                viewBox.y = startViewBoxY - (e.clientY - startPanY) / zoomLevel;
                draw.viewbox(viewBox.x, viewBox.y, viewBox.width, viewBox.height);
            }};
            const endPanning = (e) => {{
                if (selectionBoxActive) {{
                    selectionBoxActive = false;
                    suppressHoverTooltips = false;
                    syncCanvasCursor();
                    if (selectionBoxRect) {{
                        const latestPt = e ? draw.point(e.clientX, e.clientY) : null;
                        selectionBoxEnd = latestPt || selectionBoxEnd || selectionBoxStart;
                        selectionBoxEndScreen = e ? {{ x: e.clientX, y: e.clientY }} : selectionBoxEndScreen;
                        const selectionBoundsScreen = normalizeBounds(selectionBoxStartScreen, selectionBoxEndScreen) || getScreenBounds(selectionBoxRect);
                        const selectionBoundsSvg = normalizeBounds(selectionBoxStart, selectionBoxEnd);
                        selectionBoxRect.remove();
                        selectionBoxRect = null;
                        selectionBoxStart = null;
                        selectionBoxEnd = null;
                        selectionBoxStartScreen = null;
                        selectionBoxEndScreen = null;
                        const selectedEntries = [];
                        const hitScreen = (box) => {{
                            if (!box || !selectionBoundsScreen) return false;
                            return box.right >= selectionBoundsScreen.left && box.left <= selectionBoundsScreen.right && box.bottom >= selectionBoundsScreen.top && box.top <= selectionBoundsScreen.bottom;
                        }};
                        Object.keys(protboxMap).forEach(pid => {{
                            const el = draw.findOne(`[data-id=\"${{pid}}\"]`);
                            if (!el) return;
                            let hit = false;
                            if (selectionBoundsSvg) {{
                                const boxSvg = getSvgBounds(el);
                                if (boxSvg) {{
                                    const px1 = boxSvg.left;
                                    const py1 = boxSvg.top;
                                    const px2 = boxSvg.right;
                                    const py2 = boxSvg.bottom;
                                    hit = px2 >= selectionBoundsSvg.left && px1 <= selectionBoundsSvg.right && py2 >= selectionBoundsSvg.top && py1 <= selectionBoundsSvg.bottom;
                                }}
                            }}
                            if (!hit) {{
                                const box = getScreenBounds(el);
                                hit = hitScreen(box);
                            }}
                            if (hit) selectedEntries.push({{ type: 'prot-box', id: pid, protboxId: pid }});
                        }});
                        // Text boxes (including shapes rendered as text-box with shape_type)
                        const textEls = draw.find('[data-type=\"text-box\"]') || [];
                        textEls.forEach(el => {{
                            const tid = el.attr('data-id');
                            if (!tid) return;
                            const box = getScreenBounds(el);
                            if (hitScreen(box)) selectedEntries.push({{ type: 'text-box', id: tid }});
                        }});
                        // Compounds (treated as shapes)
                        const compoundEls = draw.find('[data-type=\"compound\"]') || [];
                        compoundEls.forEach(el => {{
                            const cid = el.attr('data-id');
                            if (!cid) return;
                            const box = getScreenBounds(el);
                            if (hitScreen(box)) selectedEntries.push({{ type: 'compound', id: cid }});
                        }});
                        // Arrows
                        const seenArrowIds = new Set();
                        const arrowEls = draw.find('[data-type=\"arrow-hitbox\"], [data-type=\"arrow\"]') || [];
                        arrowEls.forEach(el => {{
                            const rawArrowId = el.attr('data-arrow-id') || el.attr('data-id') || '';
                            const aid = String(rawArrowId || '').replace(/_(hit|head|start|end|mid)$/, '');
                            if (!aid || seenArrowIds.has(aid)) return;
                            const box = getScreenBounds(el);
                            if (!hitScreen(box)) return;
                            seenArrowIds.add(aid);
                            selectedEntries.push({{ type: 'arrow', id: aid }});
                        }});
                        deselectElement();
                        selectedEntries.forEach((entry, idx) => {{
                            const target = draw.findOne(`[data-id=\"${{entry.id}}\"]`);
                            if (target) selectElement(target, entry.type, entry.id, entry.protboxId || null, {{ additive: idx > 0 }});
                        }});
                suppressNextBackgroundClick = true;
            }}
            return;
        }}
                if (isPanning) {{
                    isPanning = false;
                    suppressHoverTooltips = false;
                    syncCanvasCursor();
                }}
            }};
            const resetView = () => {{
                zoomLevel = 1;
                viewBox = {{ x: 0, y: 0, width: {max_x}, height: {max_y} }};
                draw.viewbox(viewBox.x, viewBox.y, viewBox.width, viewBox.height);
            }};
            if (mkHistory && typeof mkHistory.dispose === 'function') {{
                mkHistory.dispose();
            }}
            mkHistory = null;
            mkHistory = createHistoryManager();
            const snapToHandle = (x, y, protboxId, side, isDashed = false) => {{
                const pb = protboxMap[protboxId];
                if (!pb) return {{ x, y }};
                const handleDist = isDashed ? 0 : protboxHandleDists[protboxId]?.[side] || 5;
                const px = pb.x || 0, py = pb.y || 0, width = pb.width || 46, height = pb.height || 17;
                let snapX = x, snapY = y, isSnapped = false;
                let handleX1, handleY1, handleX2, handleY2;
                if (side === 'North') {{handleX1 = px; handleY1 = py - handleDist; handleX2 = px + width; handleY2 = py - handleDist;}} 
                else if (side === 'South') {{handleX1 = px; handleY1 = py + height + handleDist; handleX2 = px + width; handleY2 = py + height + handleDist;}} 
                else if (side === 'West') {{handleX1 = px - handleDist; handleY1 = py; handleX2 = px - handleDist; handleY2 = py + height;}} 
                else if (side === 'East') {{handleX1 = px + width + handleDist; handleY1 = py; handleX2 = px + width + handleDist; handleY2 = py + height;}}
                if (side === 'North' || side === 'South') {{
                    if (Math.abs(y - handleY1) <= snapRadius && x >= handleX1 && x <= handleX2) {{
                        snapY = handleY1; snapX = Math.max(handleX1, Math.min(handleX2, x)); isSnapped = true;
                    }}
                }} else if (side === 'West' || side === 'East') {{
                    if (Math.abs(x - handleX1) <= snapRadius && y >= handleY1 && y <= handleY2) {{
                        snapX = handleX1; snapY = Math.max(handleY1, Math.min(handleY2, y)); isSnapped = true;
                    }}
                }}
                return {{ x: snapX, y: snapY, isSnapped, protbox_id: protboxId, side }};
            }};
            var snapPointToPreferredAxis = typeof snapPointToPreferredAxis === 'function' ? snapPointToPreferredAxis : function(point, anchor) {{
                if (!anchor) return point;
                const dx = point.x - anchor.x;
                const dy = point.y - anchor.y;
                if (!Number.isFinite(dx) || !Number.isFinite(dy)) {{
                    return point;
                }}
                if (Math.abs(dx) < 1e-6 && Math.abs(dy) < 1e-6) {{
                    return point;
                }}
                const angleDeg = (Math.atan2(dy, dx) * 180 / Math.PI + 360) % 360;
                let closestAxis = null;
                let smallestDiff = Infinity;
                AXIS_SNAP_ANGLES.forEach(axisAngle => {{
                    let diff = Math.abs(angleDeg - axisAngle);
                    if (diff > 180) diff = 360 - diff;
                    if (diff < smallestDiff) {{
                        smallestDiff = diff;
                        closestAxis = axisAngle;
                    }}
                }});
                if (closestAxis !== null && smallestDiff <= AXIS_SNAP_TOLERANCE_DEG) {{
                    if (closestAxis % 180 === 0) {{
                        return {{ x: point.x, y: anchor.y }};
                    }}
                    return {{ x: anchor.x, y: point.y }};
                }}
                return point;
            }};
            var isPointNearProtboxSnapZone = typeof isPointNearProtboxSnapZone === 'function' ? isPointNearProtboxSnapZone : function(x, y, arrow) {{
                if (!arrowSideSnapEnabled) return false;
                if (!arrow) return false;
                for (const protboxId in protboxMap) {{
                    for (const side of ['North', 'South', 'West', 'East']) {{
                        const candidate = snapToHandle(x, y, protboxId, side, arrow.line === 'dashed_arrow');
                        if (candidate.isSnapped) {{
                            return true;
                        }}
                    }}
                }}
                return false;
            }};
            var isPointNearArrowSnapZone = typeof isPointNearArrowSnapZone === 'function' ? isPointNearArrowSnapZone : function(x, y, currentArrowId = null) {{
                if (!Array.isArray(arrows) || !arrows.length || !draw) {{
                    return false;
                }}
                for (let idx = 0; idx < arrows.length; idx++) {{
                    const arrowId = `arrow_${{idx}}`;
                    if (arrowId === currentArrowId) continue;
                    const otherLine = draw.find(`[data-id="${{arrowId}}"]`)[0];
                    if (!otherLine) continue;
                    const ox1 = parseFloat(otherLine.attr('x1'));
                    const oy1 = parseFloat(otherLine.attr('y1'));
                    const ox2 = parseFloat(otherLine.attr('x2'));
                    const oy2 = parseFloat(otherLine.attr('y2'));
                    if (Number.isFinite(ox1) && Number.isFinite(oy1) && Math.hypot(x - ox1, y - oy1) <= snapRadius) {{
                        return true;
                    }}
                    if (Number.isFinite(ox2) && Number.isFinite(oy2) && Math.hypot(x - ox2, y - oy2) <= snapRadius) {{
                        return true;
                    }}
                }}
                return false;
            }};
            const updateAttachedArrows = (arrowId, endType) => {{
                if (!attachedBy[arrowId] || !attachedBy[arrowId][endType]) return;
                const masterArrow = getArrowById(arrowId);
                if (!masterArrow) return;
                const masterX = endType === 'start' ? Number(masterArrow.x1 || 0) : Number(masterArrow.x2 || 0);
                const masterY = endType === 'start' ? Number(masterArrow.y1 || 0) : Number(masterArrow.y2 || 0);
                attachedBy[arrowId][endType].forEach(slaveInfo => {{
                    const slaveArrowId = slaveInfo.slave;
                    const slaveEnd = slaveInfo.slaveEnd;
                    const slaveArrow = getArrowById(slaveArrowId);
                    if (!slaveArrow) return;
                    if (slaveEnd === 'start') {{
                        slaveArrow.x1 = masterX;
                        slaveArrow.y1 = masterY;
                    }} else {{
                        slaveArrow.x2 = masterX;
                        slaveArrow.y2 = masterY;
                    }}
                    refreshArrowGeometry(slaveArrowId);
                }});
            }};
            const updateArrowAttachments = (arrowId, endType, x, y) => {{
                const arrow = getArrowById(arrowId);
                if (!arrow) return {{ x, y, isSnapped: false }};
                const num = endType === 'start' ? 1 : 2;
                const oldMaster = arrow[`attached_arrow_${{num}}`];
                const oldMasterEnd = arrow[`attached_end_${{num}}`];
                if (oldMaster && oldMasterEnd) {{
                    if (attachedBy[oldMaster] && attachedBy[oldMaster][oldMasterEnd]) {{
                        attachedBy[oldMaster][oldMasterEnd] = attachedBy[oldMaster][oldMasterEnd].filter(s => s.slave !== arrowId);
                        if (attachedBy[oldMaster][oldMasterEnd].length === 0) delete attachedBy[oldMaster][oldMasterEnd];
                        if (Object.keys(attachedBy[oldMaster]).length === 0) delete attachedBy[oldMaster];
                    }}
                }}
                let snapped = {{ x, y, isSnapped: false }};
                if (arrowSideSnapEnabled) {{
                    for (let protboxId in protboxMap) {{
                        for (let side of ['North', 'South', 'West', 'East']) {{
                            const result = snapToHandle(x, y, protboxId, side, arrow.line === 'dashed_arrow');
                            if (result.isSnapped) {{
                                snapped = result;
                                break;
                            }}
                        }}
                        if (snapped.isSnapped) break;
                    }}
                }}
                if (!snapped.isSnapped && arrow.line === 'line') {{
                    for (let otherIndex = 0; otherIndex < arrows.length; otherIndex++) {{
                        if (`arrow_${{otherIndex}}` === arrowId) continue;
                        const otherArrowId = `arrow_${{otherIndex}}`;
                        const otherLine = draw.find(`[data-id="${{otherArrowId}}"]`)[0];
                        if (!otherLine) continue;
                        const otherX1 = parseFloat(otherLine.attr('x1')), otherY1 = parseFloat(otherLine.attr('y1'));
                        const otherX2 = parseFloat(otherLine.attr('x2')), otherY2 = parseFloat(otherLine.attr('y2'));
                        const dist1 = Math.sqrt((x - otherX1)**2 + (y - otherY1)**2);
                        if (dist1 <= snapRadius) {{
                            snapped = {{x: otherX1, y: otherY1, isSnapped: true, arrow_id: otherArrowId, arrow_end: 'start'}};
                            break;
                        }}
                        const dist2 = Math.sqrt((x - otherX2)**2 + (y - otherY2)**2);
                        if (dist2 <= snapRadius) {{
                            snapped = {{x: otherX2, y: otherY2, isSnapped: true, arrow_id: otherArrowId, arrow_end: 'end'}};
                            break;
                        }}
                    }}
                }}
                const startHandle = arrowHandleGroups[arrowId]?.startHandle;
                const endHandle = arrowHandleGroups[arrowId]?.endHandle;
                const headHitbox = arrowHandleGroups[arrowId]?.headHitbox;
                let x1 = Number(arrow.x1 || 0);
                let y1 = Number(arrow.y1 || 0);
                let x2 = Number(arrow.x2 || 0);
                let y2 = Number(arrow.y2 || 0);
                if (endType === 'start') {{
                    x1 = snapped.x;
                    y1 = snapped.y;
                    if (startHandle) startHandle.cx(x1).cy(y1);
                }} else {{
                    x2 = snapped.x;
                    y2 = snapped.y;
                    if (endHandle) endHandle.cx(x2).cy(y2);
                }}
                if (headHitbox) headHitbox.cx(x2).cy(y2);
                arrow.x1 = x1;
                arrow.y1 = y1;
                arrow.x2 = x2;
                arrow.y2 = y2;
                if (!isArrowBent(arrow)) {{
                    arrow.control_points = [];
                }}
                refreshArrowGeometry(arrowId);
                if (snapped.isSnapped) {{
                    if (snapped.protbox_id) {{
                        const {{ protbox_id, side }} = snapped;
                        attachments[protbox_id] = attachments[protbox_id] || {{}};
                        attachments[protbox_id][side] = attachments[protbox_id][side] || [];
                        if (!attachments[protbox_id][side].some(att => att.arrow === arrow && att.type === endType)) {{
                            attachments[protbox_id][side].push({{ type: endType, arrow, arrowId }});
                        }}
                        arrow[`protbox_id_${{num}}`] = protbox_id;
                        arrow[`protbox_id_${{num}}_side`] = side;
                        delete arrow[`attached_arrow_${{num}}`];
                        delete arrow[`attached_end_${{num}}`];
                    }} else if (snapped.arrow_id) {{
                        arrow[`attached_arrow_${{num}}`] = snapped.arrow_id;
                        arrow[`attached_end_${{num}}`] = snapped.arrow_end;
                        delete arrow[`protbox_id_${{num}}`];
                        delete arrow[`protbox_id_${{num}}_side`];
                        const masterId = snapped.arrow_id;
                        const masterEnd = snapped.arrow_end;
                        attachedBy[masterId] = attachedBy[masterId] || {{start: [], end: []}};
                        attachedBy[masterId][masterEnd].push({{slave: arrowId, slaveEnd: endType}});
                    }}
                }} else {{
                    delete arrow[`attached_arrow_${{num}}`];
                    delete arrow[`attached_end_${{num}}`];
                    delete arrow[`protbox_id_${{num}}`];
                    delete arrow[`protbox_id_${{num}}_side`];
                    Object.keys(attachments).forEach(protboxId => {{
                        Object.keys(attachments[protboxId]).forEach(side => {{
                            attachments[protboxId][side] = attachments[protboxId][side].filter(att => !(att.arrow === arrow && att.type === endType));
                            if (attachments[protboxId][side].length === 0) delete attachments[protboxId][side];
                        }});
                        if (Object.keys(attachments[protboxId]).length === 0) delete attachments[protboxId];
                    }});
                }}
                const startProtboxId = arrow.protbox_id_1;
                const startSide = arrow.protbox_id_1_side;
                const endProtboxId = arrow.protbox_id_2;
                const endSide = arrow.protbox_id_2_side;
                if (startProtboxId && startSide) updateArrowPositions(startProtboxId, startSide);
                if (endProtboxId && endSide) updateArrowPositions(endProtboxId, endSide);
                return snapped;
            }};
            const updateArrowPositions = (protboxId, side) => {{
                if (!attachments[protboxId]?.[side]) return;
                const attachList = attachments[protboxId][side];
                const pb = protboxMap[protboxId];
                if (!pb) return;
                attachList.forEach(attachment => {{
                    const {{ arrow, type: endType, arrowId }} = attachment;
                    let arrowElement = draw.find(`[data-id="${{arrowId}}"]`)[0];
                    let arrowHitbox = draw.find(`[data-id="${{arrowId}}_hit"]`)[0];
                    let arrowHead = draw.find(`[data-id="${{arrowId}}_head"]`)[0];
                    if (!arrowElement) {{
                        // Draw on demand if the element has not been created yet
                        drawArrows([arrow], {{ force: true }});
                        arrowElement = draw.find(`[data-id="${{arrowId}}"]`)[0];
                        arrowHitbox = draw.find(`[data-id="${{arrowId}}_hit"]`)[0];
                        arrowHead = draw.find(`[data-id="${{arrowId}}_head"]`)[0];
                        if (!arrowElement) {{
                            console.warn && console.warn('mk: missing arrow element for', arrowId);
                            return;
                        }}
                    }}
                    const id1 = arrow.protbox_id_1, side1 = arrow.protbox_id_1_side, box1 = protboxMap[id1];
                    const id2 = arrow.protbox_id_2, side2 = arrow.protbox_id_2_side, box2 = protboxMap[id2];
                    let x1, y1;
                    if (arrow.attached_arrow_1) {{
                        const attId = arrow.attached_arrow_1;
                        const attEnd = arrow.attached_end_1;
                        const attLine = draw.find(`[data-id="${{attId}}"]`)[0];
                        x1 = parseFloat(attLine.attr(attEnd === 'start' ? 'x1' : 'x2'));
                        y1 = parseFloat(attLine.attr(attEnd === 'start' ? 'y1' : 'y2'));
                    }} else if (id1 && side1 && box1) {{
                        let frac1 = arrow.line === 'dashed_arrow' ? 0.5 : (attachments[id1][side1].findIndex(att => att.arrow === arrow) + 1) / (attachments[id1][side1].length + 1);
                        const width1 = box1.width || 46, height1 = box1.height || 17;
                        const handleDist1 = arrow.line === 'dashed_arrow' ? 0 : protboxHandleDists[id1]?.[side1] || 5;
                        if (side1 === 'North') {{ x1 = box1.x + frac1 * width1; y1 = box1.y - handleDist1; }}
                        else if (side1 === 'South') {{ x1 = box1.x + frac1 * width1; y1 = box1.y + height1 + handleDist1; }}
                        else if (side1 === 'West') {{ x1 = box1.x - handleDist1; y1 = box1.y + frac1 * height1; }}
                        else if (side1 === 'East') {{ x1 = box1.x + width1 + handleDist1; y1 = box1.y + frac1 * height1; }}
                    }} else {{
                        x1 = parseFloat(arrowElement.attr('x1') || arrow.x1 || 0);
                        y1 = parseFloat(arrowElement.attr('y1') || arrow.y1 || 0);
                    }}
                    let x2, y2;
                    if (arrow.attached_arrow_2) {{
                        const attId = arrow.attached_arrow_2;
                        const attEnd = arrow.attached_end_2;
                        const attLine = draw.find(`[data-id="${{attId}}"]`)[0];
                        x2 = parseFloat(attLine.attr(attEnd === 'start' ? 'x1' : 'x2'));
                        y2 = parseFloat(attLine.attr(attEnd === 'start' ? 'y1' : 'y2'));
                    }} else if (id2 && side2 && box2) {{
                        let frac2 = arrow.line === 'dashed_arrow' ? 0.5 : (attachments[id2][side2].findIndex(att => att.arrow === arrow) + 1) / (attachments[id2][side2].length + 1);
                        const width2 = box2.width || 46, height2 = box2.height || 17;
                        const handleDist2 = arrow.line === 'dashed_arrow' ? 0 : protboxHandleDists[id2]?.[side2] || 5;
                        if (side2 === 'North') {{ x2 = box2.x + frac2 * width2; y2 = box2.y - handleDist2; }}
                        else if (side2 === 'South') {{ x2 = box2.x + frac2 * width2; y2 = box2.y + height2 + handleDist2; }}
                        else if (side2 === 'West') {{ x2 = box2.x - handleDist2; y2 = box2.y + frac2 * height2; }}
                        else if (side2 === 'East') {{ x2 = box2.x + width2 + handleDist2; y2 = box2.y + frac2 * height2; }}
                    }} else {{
                        x2 = parseFloat(arrowElement.attr('x2') || arrow.x2 || 0);
                        y2 = parseFloat(arrowElement.attr('y2') || arrow.y2 || 0);
                    }}
                    arrow.x1 = x1;
                    arrow.y1 = y1;
                    arrow.x2 = x2;
                    arrow.y2 = y2;
                    refreshArrowGeometry(arrowId);
                }});
            }};
            const PROTBOX_SNAP_DISTANCE = 2;
            const PROTBOX_UNSNAP_OFFSET = 5;
            const ALIGNMENT_TOLERANCE = 2;
            const SNAP_SEARCH_MARGIN = 24;
            let protboxDragInProgress = false;
            const dirtyProtboxIds = new Set();
            const alignmentGuides = [];
            const markProtboxDirty = (protboxId) => {{
                if (protboxId !== undefined && protboxId !== null) {{
                    dirtyProtboxIds.add(String(protboxId));
                }}
            }};
            const flushDirtyProtboxes = () => {{
                if (!dirtyProtboxIds.size) return;
                const ids = Array.from(dirtyProtboxIds);
                dirtyProtboxIds.clear();
                ids.forEach(pid => refreshGroupsForProtbox(pid));
            }};
            const clearAlignmentGuides = () => {{
                while (alignmentGuides.length) {{
                    const g = alignmentGuides.pop();
                    try {{ g.remove(); }} catch (err) {{}}
                }}
            }};
            const addAlignmentGuide = (x1, y1, x2, y2) => {{
                const line = alignmentGuideGroup.line(x1, y1, x2, y2).stroke({{ color: '#ff4d6a', width: 1, dasharray: '2,2' }});
                alignmentGuides.push(line);
                return line;
            }};
            const hasVerticalLineOfSight = (xLine, y1, y2, ignore = new Set()) => {{
                const minY = Math.min(y1, y2), maxY = Math.max(y1, y2);
                for (const pid in protboxMap) {{
                    if (ignore.has(pid)) continue;
                    const box = protboxMap[pid];
                    if (!box) continue;
                    const bx2 = (box.x || 0) + (box.width || 0);
                    const by2 = (box.y || 0) + (box.height || 0);
                    if (xLine >= (box.x || 0) && xLine <= bx2 && by2 > minY && (box.y || 0) < maxY) {{
                        return false;
                    }}
                }}
                return true;
            }};
            const hasHorizontalLineOfSight = (yLine, x1, x2, ignore = new Set()) => {{
                const minX = Math.min(x1, x2), maxX = Math.max(x1, x2);
                for (const pid in protboxMap) {{
                    if (ignore.has(pid)) continue;
                    const box = protboxMap[pid];
                    if (!box) continue;
                    const bx2 = (box.x || 0) + (box.width || 0);
                    const by2 = (box.y || 0) + (box.height || 0);
                    if (yLine >= (box.y || 0) && yLine <= by2 && bx2 > minX && (box.x || 0) < maxX) {{
                        return false;
                    }}
                }}
                return true;
            }};
            const linkProtboxes = (idA, idB, axis, sideA = null, sideB = null) => {{
                if (!idA || !idB || idA === idB) return;
                protboxLinks[idA] = protboxLinks[idA] || {{}};
                protboxLinks[idB] = protboxLinks[idB] || {{}};
                protboxLinks[idA][idB] = {{ axis: axis || null, side: sideA, otherSide: sideB }};
                protboxLinks[idB][idA] = {{ axis: axis || null, side: sideB, otherSide: sideA }};
            }};
            const unlinkPair = (idA, idB) => {{
                if (!idA || !idB) return;
                if (protboxLinks[idA]) {{
                    delete protboxLinks[idA][idB];
                    if (!Object.keys(protboxLinks[idA]).length) delete protboxLinks[idA];
                }}
                if (protboxLinks[idB]) {{
                    delete protboxLinks[idB][idA];
                    if (!Object.keys(protboxLinks[idB]).length) delete protboxLinks[idB];
                }}
            }};
            const pickSideFromTheta = (thetaDeg) => {{
                if (thetaDeg >= -45 && thetaDeg < 45) return 'East';
                if (thetaDeg >= 45 && thetaDeg < 135) return 'South';
                if (thetaDeg >= -135 && thetaDeg < -45) return 'North';
                return 'West';
            }};
            const oppositeSide = (side) => {{
                const map = {{ East: 'West', West: 'East', North: 'South', South: 'North' }};
                return map[side] || side;
            }};
            const chooseShortestProtboxSides = (idA, idB, buffer = 3) => {{
                const a = protboxMap[idA], b = protboxMap[idB];
                if (!a || !b) return null;
                const sideCenters = (pb, side) => {{
                    const x = pb.x || 0, y = pb.y || 0, w = pb.width || 0, h = pb.height || 0;
                    switch (side) {{
                        case 'North': return {{ x: x + w / 2, y: y - buffer }};
                        case 'South': return {{ x: x + w / 2, y: y + h + buffer }};
                        case 'West': return {{ x: x - buffer, y: y + h / 2 }};
                        case 'East': return {{ x: x + w + buffer, y: y + h / 2 }};
                        default: return {{ x: x + w / 2, y: y + h / 2 }};
                    }}
                }};
                const sides = ['North', 'South', 'West', 'East'];
                let best = null;
                sides.forEach(sideA => {{
                    sides.forEach(sideB => {{
                        const p1 = sideCenters(a, sideA);
                        const p2 = sideCenters(b, sideB);
                        const dx = p2.x - p1.x;
                        const dy = p2.y - p1.y;
                        const dist = Math.hypot(dx, dy);
                        if (!best || dist < best.dist) {{
                            best = {{ sideA, sideB, dist }};
                        }}
                    }});
                }});
                return best ? {{ sideA: best.sideA, sideB: best.sideB }} : null;
            }};
            const chooseShortestProtboxPoints = (idA, idB, buffer = 3) => {{
                const a = protboxMap[idA], b = protboxMap[idB];
                if (!a || !b) return null;
                const ax1 = (a.x || 0) - buffer, ay1 = (a.y || 0) - buffer;
                const ax2 = (a.x || 0) + (a.width || 0) + buffer, ay2 = (a.y || 0) + (a.height || 0) + buffer;
                const bx1 = (b.x || 0) - buffer, by1 = (b.y || 0) - buffer;
                const bx2 = (b.x || 0) + (b.width || 0) + buffer, by2 = (b.y || 0) + (b.height || 0) + buffer;
                const shortestRectPoints = (ra, rb) => {{
                    const clamp = (value, min, max) => Math.max(min, Math.min(max, value));
                    let xA = 0, yA = 0, xB = 0, yB = 0;
                    if (ra.x2 < rb.x1) {{
                        xA = ra.x2;
                        xB = rb.x1;
                    }} else if (rb.x2 < ra.x1) {{
                        xA = ra.x1;
                        xB = rb.x2;
                    }} else {{
                        const overlapMin = Math.max(ra.x1, rb.x1);
                        const overlapMax = Math.min(ra.x2, rb.x2);
                        const sharedX = clamp((ra.cx + rb.cx) / 2, overlapMin, overlapMax);
                        xA = sharedX;
                        xB = sharedX;
                    }}
                    if (ra.y2 < rb.y1) {{
                        yA = ra.y2;
                        yB = rb.y1;
                    }} else if (rb.y2 < ra.y1) {{
                        yA = ra.y1;
                        yB = rb.y2;
                    }} else {{
                        const overlapMin = Math.max(ra.y1, rb.y1);
                        const overlapMax = Math.min(ra.y2, rb.y2);
                        const sharedY = clamp((ra.cy + rb.cy) / 2, overlapMin, overlapMax);
                        yA = sharedY;
                        yB = sharedY;
                    }}
                    return {{ p1: {{ x: xA, y: yA }}, p2: {{ x: xB, y: yB }} }};
                }};
                return shortestRectPoints(
                    {{ x1: ax1, y1: ay1, x2: ax2, y2: ay2, cx: (a.x || 0) + (a.width || 0) / 2, cy: (a.y || 0) + (a.height || 0) / 2 }},
                    {{ x1: bx1, y1: by1, x2: bx2, y2: by2, cx: (b.x || 0) + (b.width || 0) / 2, cy: (b.y || 0) + (b.height || 0) / 2 }}
                );
            }};
            const shortestRectPoints = (rectA, rectB, buffer = 3) => {{
                const a = {{
                    x1: (rectA.x || 0) - buffer,
                    y1: (rectA.y || 0) - buffer,
                    x2: (rectA.x || 0) + (rectA.width || 0) + buffer,
                    y2: (rectA.y || 0) + (rectA.height || 0) + buffer,
                    cx: (rectA.x || 0) + (rectA.width || 0) / 2,
                    cy: (rectA.y || 0) + (rectA.height || 0) / 2,
                }};
                const b = {{
                    x1: (rectB.x || 0) - buffer,
                    y1: (rectB.y || 0) - buffer,
                    x2: (rectB.x || 0) + (rectB.width || 0) + buffer,
                    y2: (rectB.y || 0) + (rectB.height || 0) + buffer,
                    cx: (rectB.x || 0) + (rectB.width || 0) / 2,
                    cy: (rectB.y || 0) + (rectB.height || 0) / 2,
                }};
                const clamp = (value, min, max) => Math.max(min, Math.min(max, value));
                let xA = 0, yA = 0, xB = 0, yB = 0;
                if (a.x2 < b.x1) {{
                    xA = a.x2;
                    xB = b.x1;
                }} else if (b.x2 < a.x1) {{
                    xA = a.x1;
                    xB = b.x2;
                }} else {{
                    const overlapMin = Math.max(a.x1, b.x1);
                    const overlapMax = Math.min(a.x2, b.x2);
                    const sharedX = clamp((a.cx + b.cx) / 2, overlapMin, overlapMax);
                    xA = sharedX;
                    xB = sharedX;
                }}
                if (a.y2 < b.y1) {{
                    yA = a.y2;
                    yB = b.y1;
                }} else if (b.y2 < a.y1) {{
                    yA = a.y1;
                    yB = b.y2;
                }} else {{
                    const overlapMin = Math.max(a.y1, b.y1);
                    const overlapMax = Math.min(a.y2, b.y2);
                    const sharedY = clamp((a.cy + b.cy) / 2, overlapMin, overlapMax);
                    yA = sharedY;
                    yB = sharedY;
                }}
                return {{ p1: {{ x: xA, y: yA }}, p2: {{ x: xB, y: yB }} }};
            }};
            const rectAnchorPoint = (rect, side, buffer = 5) => {{
                const x = rect.x || 0, y = rect.y || 0, w = rect.width || 0, h = rect.height || 0;
                switch (side) {{
                    case 'North': return {{ x: x + w / 2, y: y - buffer }};
                    case 'South': return {{ x: x + w / 2, y: y + h + buffer }};
                    case 'West': return {{ x: x - buffer, y: y + h / 2 }};
                    case 'East': return {{ x: x + w + buffer, y: y + h / 2 }};
                    default: return {{ x: x + w / 2, y: y + h / 2 }};
                }}
            }};
            const groupCollapseTolerance = 8;
            const buildSelectionConnectNodes = () => {{
                const nodes = [];
                const usedProtboxes = new Set();
                const usedGroups = new Set();
                const tryCollapseGroup = (groupId) => {{
                    const members = collectMembersForGroup(groupId);
                    if (!Array.isArray(members) || members.length < 2) return null;
                    if (members.some(member => !member || member.type !== 'prot-box')) return null;
                    const boxes = members.map(member => {{
                        const pid = normalizeProtboxId(member.id);
                        const pb = pid ? protboxMap[pid] : null;
                        return pid && pb ? {{ id: pid, x: pb.x || 0, y: pb.y || 0, width: pb.width || 0, height: pb.height || 0, cx: (pb.x || 0) + (pb.width || 0) / 2, cy: (pb.y || 0) + (pb.height || 0) / 2 }} : null;
                    }}).filter(Boolean);
                    if (boxes.length !== members.length) return null;
                    const horizontal = [...boxes].sort((a, b) => a.x - b.x || a.y - b.y);
                    const vertical = [...boxes].sort((a, b) => a.y - b.y || a.x - b.x);
                    const isHorizontal = horizontal.every((box, idx) => {{
                        if (idx === 0) return true;
                        const prev = horizontal[idx - 1];
                        const gap = box.x - (prev.x + prev.width);
                        return Math.abs(box.cy - prev.cy) <= groupCollapseTolerance && gap >= -2 && gap <= groupCollapseTolerance;
                    }});
                    const isVertical = vertical.every((box, idx) => {{
                        if (idx === 0) return true;
                        const prev = vertical[idx - 1];
                        const gap = box.y - (prev.y + prev.height);
                        return Math.abs(box.cx - prev.cx) <= groupCollapseTolerance && gap >= -2 && gap <= groupCollapseTolerance;
                    }});
                    if (!isHorizontal && !isVertical) return null;
                    const minX = Math.min(...boxes.map(box => box.x));
                    const minY = Math.min(...boxes.map(box => box.y));
                    const maxX = Math.max(...boxes.map(box => box.x + box.width));
                    const maxY = Math.max(...boxes.map(box => box.y + box.height));
                    return {{
                        key: `group:${{groupId}}`,
                        kind: 'group',
                        id: `${{groupId}}`,
                        members: boxes.map(box => box.id),
                        x: minX,
                        y: minY,
                        width: maxX - minX,
                        height: maxY - minY,
                        cx: (minX + maxX) / 2,
                        cy: (minY + maxY) / 2,
                    }};
                }};
                selectionMap.forEach(entry => {{
                    if (!entry) return;
                    if (entry.type === 'prot-box') {{
                        const pid = normalizeProtboxId(entry.id);
                        const pb = pid ? protboxMap[pid] : null;
                        if (!pid || !pb || usedProtboxes.has(pid)) return;
                        usedProtboxes.add(pid);
                        nodes.push({{
                            key: `prot:${{pid}}`,
                            kind: 'prot-box',
                            id: pid,
                            members: [pid],
                            x: pb.x || 0,
                            y: pb.y || 0,
                            width: pb.width || 0,
                            height: pb.height || 0,
                            cx: (pb.x || 0) + (pb.width || 0) / 2,
                            cy: (pb.y || 0) + (pb.height || 0) / 2,
                        }});
                        return;
                    }}
                    if (entry.type === 'group') {{
                        const gid = `${{entry.id}}`;
                        if (usedGroups.has(gid)) return;
                        usedGroups.add(gid);
                        const collapsed = tryCollapseGroup(gid);
                        if (collapsed) {{
                            collapsed.members.forEach(pid => usedProtboxes.add(pid));
                            nodes.push(collapsed);
                            return;
                        }}
                        collectProtboxesForGroup(gid).forEach(pid => {{
                            const norm = normalizeProtboxId(pid);
                            const pb = norm ? protboxMap[norm] : null;
                            if (!norm || !pb || usedProtboxes.has(norm)) return;
                            usedProtboxes.add(norm);
                            nodes.push({{
                                key: `prot:${{norm}}`,
                                kind: 'prot-box',
                                id: norm,
                                members: [norm],
                                x: pb.x || 0,
                                y: pb.y || 0,
                                width: pb.width || 0,
                                height: pb.height || 0,
                                cx: (pb.x || 0) + (pb.width || 0) / 2,
                                cy: (pb.y || 0) + (pb.height || 0) / 2,
                            }});
                        }});
                    }}
                }});
                return nodes;
            }};
            const protboxAnchorPoint = (pid, side) => {{
                const pb = protboxMap[pid];
                if (!pb) return {{ x: 0, y: 0 }};
                const dists = protboxHandleDists[pid] || {{ North: 5, South: 5, West: 5, East: 5 }};
                const x = pb.x || 0, y = pb.y || 0, w = pb.width || 0, h = pb.height || 0;
                switch (side) {{
                    case 'North': return {{ x: x + w / 2, y: y - dists.North }};
                    case 'South': return {{ x: x + w / 2, y: y + h + dists.South }};
                    case 'West': return {{ x: x - dists.West, y: y + h / 2 }};
                    case 'East': return {{ x: x + w + dists.East, y: y + h / 2 }};
                    default: return {{ x: x + w / 2, y: y + h / 2 }};
                }}
            }};
            const createInteractionBetweenProtboxes = (idA, idB, type = 'arrow', options = {{}}) => {{
                const a = protboxMap[idA], b = protboxMap[idB];
                if (!a || !b) return;
                const useShortestFree = options.side_mode === 'shortest_free';
                let sideA = null;
                let sideB = null;
                if (options.side_mode === 'shortest') {{
                    const pair = chooseShortestProtboxSides(idA, idB, Number.isFinite(Number(options.buffer)) ? Number(options.buffer) : 3);
                    if (pair) {{
                        sideA = pair.sideA;
                        sideB = pair.sideB;
                    }}
                }}
                if (!useShortestFree && (!sideA || !sideB)) {{
                    const acx = (a.x || 0) + (a.width || 0) / 2;
                    const acy = (a.y || 0) + (a.height || 0) / 2;
                    const bcx = (b.x || 0) + (b.width || 0) / 2;
                    const bcy = (b.y || 0) + (b.height || 0) / 2;
                    const theta = Math.atan2(bcy - acy, bcx - acx) * 180 / Math.PI;
                    sideA = pickSideFromTheta(theta);
                    sideB = oppositeSide(sideA);
                }}
                const shortestPoints = useShortestFree
                    ? chooseShortestProtboxPoints(idA, idB, Number.isFinite(Number(options.buffer)) ? Number(options.buffer) : 3)
                    : null;
                const p1 = shortestPoints ? shortestPoints.p1 : protboxAnchorPoint(idA, sideA);
                const p2 = shortestPoints ? shortestPoints.p2 : protboxAnchorPoint(idB, sideB);
                const newArrow = {{
                    line: type,
                    dashed: options.dashed === true,
                    x1: p1.x, y1: p1.y, x2: p2.x, y2: p2.y
                }};
                if (!useShortestFree) {{
                    newArrow.protbox_id_1 = idA;
                    newArrow.protbox_id_1_side = sideA;
                    newArrow.protbox_id_2 = idB;
                    newArrow.protbox_id_2_side = sideB;
                }}
                arrows.push(newArrow);
                drawArrows([newArrow], {{ force: true }});
                rebuildAttachmentsIndex();
                if (!useShortestFree) {{
                    updateArrowPositions(idA, sideA);
                    updateArrowPositions(idB, sideB);
                }}
                updateAttachedArrows(arrowIdFromIndex(arrows.length - 1), 'start');
                updateAttachedArrows(arrowIdFromIndex(arrows.length - 1), 'end');
                const arrowPayload = {{
                    line: type,
                    x1: p1.x, y1: p1.y, x2: p2.x, y2: p2.y
                }};
                if (!useShortestFree) {{
                    arrowPayload.protbox_id_1 = idA;
                    arrowPayload.protbox_id_1_side = sideA;
                    arrowPayload.protbox_id_2 = idB;
                    arrowPayload.protbox_id_2_side = sideB;
                }}
                Shiny?.setInputValue('add_arrow', arrowPayload, {{ priority: 'event' }});
                return arrowIdFromIndex(arrows.length - 1);
            }};
            const findAlignmentSnap = (movingId, movingRect) => {{
                if (!movingId || !movingRect || !shouldUseProtboxAlignmentSnap(movingId)) return null;
                const ignore = new Set([`${{movingId}}`]);
                const moving = {{
                    x: movingRect.x,
                    y: movingRect.y,
                    width: movingRect.width,
                    height: movingRect.height,
                    cx: movingRect.x + movingRect.width / 2,
                    cy: movingRect.y + movingRect.height / 2
                }};
                let bestX = null;
                let bestY = null;
                Object.keys(protboxMap).forEach(otherId => {{
                    if (otherId === `${{movingId}}`) return;
                    if (!sharesGroup(movingId, otherId)) return;
                    const other = protboxMap[otherId];
                    if (!other) return;
                    const otherGeom = {{
                        x: other.x || 0,
                        y: other.y || 0,
                        width: other.width || 0,
                        height: other.height || 0,
                    }};
                    otherGeom.cx = otherGeom.x + otherGeom.width / 2;
                    otherGeom.cy = otherGeom.y + otherGeom.height / 2;
                    const closeHorizontally =
                        Math.abs((moving.x + moving.width) - otherGeom.x) <= SNAP_SEARCH_MARGIN ||
                        Math.abs(moving.x - (otherGeom.x + otherGeom.width)) <= SNAP_SEARCH_MARGIN ||
                        Math.abs(moving.cx - otherGeom.cx) <= SNAP_SEARCH_MARGIN;
                    const closeVertically =
                        Math.abs((moving.y + moving.height) - otherGeom.y) <= SNAP_SEARCH_MARGIN ||
                        Math.abs(moving.y - (otherGeom.y + otherGeom.height)) <= SNAP_SEARCH_MARGIN ||
                        Math.abs(moving.cy - otherGeom.cy) <= SNAP_SEARCH_MARGIN;
                    if (!closeHorizontally && !closeVertically) return;
                    const localIgnore = new Set(ignore);
                    localIgnore.add(`${{otherId}}`);
                    const guideX = (moving.cx + otherGeom.cx) / 2;
                    const xTargets = [
                        {{ movingVal: moving.x, otherVal: otherGeom.x, axis: 'x', y1: moving.cy, y2: otherGeom.cy, guideX }},
                        {{ movingVal: moving.x + moving.width, otherVal: otherGeom.x + otherGeom.width, axis: 'x', y1: moving.cy, y2: otherGeom.cy, guideX }},
                        {{ movingVal: moving.cx, otherVal: otherGeom.cx, axis: 'x', y1: moving.cy, y2: otherGeom.cy, guideX }},
                    ];
                    const guideY = (moving.cy + otherGeom.cy) / 2;
                    const yTargets = [
                        {{ movingVal: moving.y, otherVal: otherGeom.y, axis: 'y', x1: moving.cx, x2: otherGeom.cx, guideY }},
                        {{ movingVal: moving.y + moving.height, otherVal: otherGeom.y + otherGeom.height, axis: 'y', x1: moving.cx, x2: otherGeom.cx, guideY }},
                        {{ movingVal: moving.cy, otherVal: otherGeom.cy, axis: 'y', x1: moving.cx, x2: otherGeom.cx, guideY }},
                    ];
                    xTargets.forEach(t => {{
                        const gap = Math.abs(t.movingVal - t.otherVal);
                        if (gap > ALIGNMENT_TOLERANCE) return;
                        if (!hasVerticalLineOfSight(t.otherVal, t.y1, t.y2, localIgnore)) return;
                        if (!bestX || gap < bestX.gap) {{
                            bestX = {{ gap, delta: t.otherVal - t.movingVal, x: t.guideX || t.otherVal, y1: t.y1, y2: t.y2 }};
                        }}
                    }});
                    yTargets.forEach(t => {{
                        const gap = Math.abs(t.movingVal - t.otherVal);
                        if (gap > ALIGNMENT_TOLERANCE) return;
                        if (!hasHorizontalLineOfSight(t.otherVal, t.x1, t.x2, localIgnore)) return;
                        if (!bestY || gap < bestY.gap) {{
                            bestY = {{ gap, delta: t.otherVal - t.movingVal, y: t.guideY || t.otherVal, x1: t.x1, x2: t.x2 }};
                        }}
                    }});
                }});
                if (!bestX && !bestY) return null;
                const guides = [];
                if (bestX) guides.push({{ x1: bestX.x, y1: bestX.y1, x2: bestX.x, y2: bestX.y2 }});
                if (bestY) guides.push({{ x1: bestY.x1, y1: bestY.y, x2: bestY.x2, y2: bestY.y }});
                return {{
                    dx: bestX ? bestX.delta : 0,
                    dy: bestY ? bestY.delta : 0,
                    guides
                }};
            }};
            const isSideFree = (protboxId, side, allowPeer = null) => {{
                if (!protboxId || !side) return true;
                const links = protboxLinks[protboxId];
                if (!links) return true;
                for (const peer in links) {{
                    if (allowPeer && peer === allowPeer) continue;
                    const meta = links[peer];
                    if (!meta) continue;
                    // Only block the side this protbox is using for that link
                    if (meta.side === side) return false;
                }}
                return true;
            }};
            const linkStillValid = (idA, idB, meta) => {{
                const a = protboxMap[idA];
                const b = protboxMap[idB];
                if (!a || !b || !meta) return false;
                const sideA = meta.side;
                const sideB = meta.otherSide;
                if (!sideA || !sideB) return false;
                const tol = PROTBOX_SNAP_DISTANCE + 0.5;
                const centerTol =  (sideA === 'East' || sideA === 'West') 
                    ? (a.height || 0)/2 + (b.height || 0)/2 + tol 
                    : (a.width || 0)/2 + (b.width || 0)/2 + tol;
                const aCx = a.x + (a.width || 0)/2;
                const aCy = a.y + (a.height || 0)/2;
                const bCx = b.x + (b.width || 0)/2;
                const bCy = b.y + (b.height || 0)/2;
                if (sideA === 'East' && sideB === 'West') {{
                    if (Math.abs((a.x + (a.width||0)) - b.x) > tol) return false;
                    if (Math.abs(aCy - bCy) > centerTol) return false;
                    return true;
                }}
                if (sideA === 'West' && sideB === 'East') {{
                    if (Math.abs(a.x - (b.x + (b.width||0))) > tol) return false;
                    if (Math.abs(aCy - bCy) > centerTol) return false;
                    return true;
                }}
                if (sideA === 'South' && sideB === 'North') {{
                    if (Math.abs((a.y + (a.height||0)) - b.y) > tol) return false;
                    if (Math.abs(aCx - bCx) > centerTol) return false;
                    return true;
                }}
                if (sideA === 'North' && sideB === 'South') {{
                    if (Math.abs(a.y - (b.y + (b.height||0))) > tol) return false;
                    if (Math.abs(aCx - bCx) > centerTol) return false;
                    return true;
                }}
                return false;
            }};
            const cleanupBrokenLinks = () => {{
                const removals = [];
                Object.keys(protboxLinks).forEach(idA => {{
                    const peers = protboxLinks[idA];
                    if (!peers) return;
                    Object.keys(peers).forEach(idB => {{
                        const meta = peers[idB];
                        if (!linkStillValid(idA, idB, meta)) {{
                            removals.push([idA, idB]);
                        }}
                    }});
                }});
                removals.forEach(pair => unlinkPair(pair[0], pair[1]));
            }};
            const unlinkProtbox = (protboxId) => {{
                const links = protboxLinks[protboxId];
                const axes = links ? Object.values(links).map(l => (l && l.axis)).filter(Boolean) : [];
                if (!links) return null;
                Object.keys(links).forEach(peerId => {{
                    if (protboxLinks[peerId]) {{
                        delete protboxLinks[peerId][protboxId];
                        if (!Object.keys(protboxLinks[peerId]).length) delete protboxLinks[peerId];
                    }}
                }});
                delete protboxLinks[protboxId];
                return axes.length ? axes[0] : null;
            }};
            const translateProtbox = (protboxId, deltaX, deltaY, options = {{}}, visitedHandles = new Set()) => {{
                if (!protboxId) return null;
                const rect = options.rect || draw.findOne(`[data-id="${{protboxId}}"]`);
                if (!rect) return null;
                const startX = rect.x();
                const startY = rect.y();
                if (!options.skipRectMove) {{
                    rect.dmove(deltaX, deltaY);
                }}
                const actualDX = rect.x() - startX;
                const actualDY = rect.y() - startY;
                const group = elementGroups[protboxId];
                if (group) {{
                    group.forEach(assocElement => {{
                        const assocType = assocElement.element.attr('data-type');
                        if (assocType === 'prot-box') return;
                        if (assocType === 'handle-line') {{
                            if (visitedHandles.has(assocElement.element)) return;
                            visitedHandles.add(assocElement.element);
                            assocElement.element.plot(
                                parseFloat(assocElement.element.attr('x1') || 0) + actualDX,
                                parseFloat(assocElement.element.attr('y1') || 0) + actualDY,
                                parseFloat(assocElement.element.attr('x2') || 0) + actualDX,
                                parseFloat(assocElement.element.attr('y2') || 0) + actualDY
                            );
                        }} else {{
                            let movedWithAppearanceScale = false;
                            if (assocType === 'prot-box-segment') {{
                                const scale = Number(activeAppearance && activeAppearance.protein_scale || 100) / 100;
                                const centerX = Number(rect.x()) + Number(rect.width()) / 2;
                                const centerY = Number(rect.y()) + Number(rect.height()) / 2;
                                movedWithAppearanceScale = moveAppearanceScaledElement(assocElement.element, actualDX, actualDY, scale, centerX, centerY);
                            }} else if (assocType === 'ptm-shape-segment' || assocType === 'ptm-shape-outline') {{
                                const ptmScale = Number(activeAppearance && activeAppearance.ptm_scale || 100) / 100;
                                if (Math.abs(ptmScale - 1) > 0.001) {{
                                    // Rebuild scaled comparison pieces from the
                                    // moved PTM shape below. Translating paths
                                    // after scaling can amplify their movement.
                                    return;
                                }}
                            }}
                            if (!movedWithAppearanceScale) assocElement.element.dmove(actualDX, actualDY);
                            if (Number.isFinite(assocElement.jsonX)) assocElement.jsonX += actualDX;
                            if (Number.isFinite(assocElement.jsonY)) assocElement.jsonY += actualDY;
                        }}
                    }});
                    const movedPtmShapes = Math.abs(Number(activeAppearance && activeAppearance.ptm_scale || 100) / 100 - 1) > 0.001
                        ? group.filter((entry) => entry.element.attr('data-type') === 'ptm-shape')
                        : [];
                    movedPtmShapes.forEach((entry) => {{
                        const shapeId = String(entry.element.attr('data-id') || '');
                        const meta = parsePtmElementId(shapeId);
                        const protein = meta ? proteinData[meta.uniprot] : null;
                        const ptm = meta && protein && protein.PTMs ? protein.PTMs[meta.ptmKey] : null;
                        if (ptm && temporalModeEnabled() && getPtmTemporalSegmentCount(ptm) > 1) {{
                            syncPtmShapeSegments(protboxId, shapeId, ptm, entry.element);
                        }}
                    }});
                }}
                const width = rect.width();
                const height = rect.height();
                const pbX = rect.x();
                const pbY = rect.y();
                if (protboxMap[protboxId]) {{
                    // Arrow endpoints are calculated from this cache, so it
                    // must reflect the moved rectangle before attachments run.
                    protboxMap[protboxId].x = pbX;
                    protboxMap[protboxId].y = pbY;
                }}
                arrows.forEach((arrow, index) => {{
                    if (!arrow) return;
                    const arrowId = arrowIdFromIndex(index);
                    let movedEndpoint = false;
                    if (normalizeProtboxId(arrow.protbox_id_1) === normalizeProtboxId(protboxId) && !arrow.protbox_id_1_side) {{
                        arrow.x1 = toCoordinateNumber(arrow.x1, 0) + actualDX;
                        arrow.y1 = toCoordinateNumber(arrow.y1, 0) + actualDY;
                        movedEndpoint = true;
                    }}
                    if (normalizeProtboxId(arrow.protbox_id_2) === normalizeProtboxId(protboxId) && !arrow.protbox_id_2_side) {{
                        arrow.x2 = toCoordinateNumber(arrow.x2, 0) + actualDX;
                        arrow.y2 = toCoordinateNumber(arrow.y2, 0) + actualDY;
                        movedEndpoint = true;
                    }}
                    if (movedEndpoint) refreshArrowGeometry(arrowId);
                }});
                if (protboxId in attachments) {{
                    Object.keys(attachments[protboxId]).forEach(side => updateArrowPositions(protboxId, side));
                }}
                updateProtboxSnapPoints(protboxId, pbX, pbY, width, height);
                if (group) {{
                    // Persist attached PTM coordinates when protboxes move so PTMs stay with the protbox on reload.
                    group.forEach(assocEntry => {{
                        const el = assocEntry?.element;
                        if (!el || !el.attr) return;
                        const assocType = String(el.attr('data-type') || '');
                        if (assocType !== 'ptm-shape' && assocType !== 'ptm-label' && assocType !== 'ptm-symbol') return;
                        const elementId = String(el.attr('data-id') || '');
                        const meta = parsePtmElementId(elementId);
                        if (!meta) return;
                        const trackedX = Number.isFinite(assocEntry?.jsonX) ? Number(assocEntry.jsonX) : null;
                        const trackedY = Number.isFinite(assocEntry?.jsonY) ? Number(assocEntry.jsonY) : null;
                        if (assocType === 'ptm-shape') {{
                            const center = getPtmShapeCenter(el);
                            const posKey = el.attr('data-pos-key');
                            recordPtmOverride(protboxId, meta.uniprot, meta.ptmKey, {{
                                shape_x: trackedX !== null ? trackedX : Number(center.x),
                                shape_y: trackedY !== null ? trackedY : Number(center.y),
                                ptm_position: posKey || null
                            }});
                            return;
                        }}
                        if (assocType === 'ptm-label') {{
                            const centeredBaseline = el.attr && String(el.attr('dominant-baseline') || '') === 'central';
                            recordPtmOverride(protboxId, meta.uniprot, meta.ptmKey, {{
                                label_x: trackedX !== null ? trackedX : Number(el.x && el.x()),
                                label_y: trackedY !== null ? trackedY : (centeredBaseline ? Number(el.y && el.y()) : (Number(el.y && el.y()) - textOffsetY)),
                                label_centering: resolveLabelCenteringFromElement(el)
                            }});
                            return;
                        }}
                        const centeredBaseline = el.attr && String(el.attr('dominant-baseline') || '') === 'central';
                        recordPtmOverride(protboxId, meta.uniprot, meta.ptmKey, {{
                            symbol_x: trackedX !== null ? trackedX : Number(el.x && el.x()),
                            symbol_y: trackedY !== null ? trackedY : (centeredBaseline ? Number(el.y && el.y()) : (Number(el.y && el.y()) - textOffsetY))
                        }});
                    }});
                }}
                if (protboxDragInProgress) {{
                    markProtboxDirty(protboxId);
                }} else {{
                    refreshGroupsForProtbox(protboxId);
                }}
                return {{ dx: actualDX, dy: actualDY }};
            }};
            const propagateLinkedMove = (anchorId, deltaX, deltaY, visited = new Set(), visitedHandles = new Set()) => {{
                if (!anchorId || visited.has(anchorId)) return;
                visited.add(anchorId);
                const links = protboxLinks[anchorId];
                if (!links) return;
                Object.keys(links).forEach(peerId => {{
                    const rect = draw.findOne(`[data-id="${{peerId}}"]`);
                    const delta = translateProtbox(peerId, deltaX, deltaY, {{ rect }}, visitedHandles) || {{ dx: deltaX, dy: deltaY }};
                    propagateLinkedMove(peerId, delta.dx, delta.dy, visited, visitedHandles);
                }});
            }};
            const maybeSnapProtbox = (movingId, rectRef = null) => {{
                if (!protboxDragInProgress) {{
                    cleanupBrokenLinks();
                }}
                const rect = rectRef || draw.findOne(`[data-id="${{movingId}}"]`);
                if (!movingId || !rect) return;
                const movingWidth = rect.width();
                const movingHeight = rect.height();
                const movingX = rect.x();
                const movingY = rect.y();
                const movingCx = movingX + movingWidth / 2;
                const movingCy = movingY + movingHeight / 2;
                let best = null;
                const considerCandidate = (gap, align, axis, otherId, movingCx, movingCy, otherCx, otherCy) => {{
                    if (gap > PROTBOX_SNAP_DISTANCE) return;
                    const centerPenalty = (align === 'left-of' || align === 'right-of') ? Math.abs(movingCy - otherCy) : Math.abs(movingCx - otherCx);
                    const score = gap + centerPenalty * 0.25; // bias toward the nearest, better-aligned box
                    if (!best || score < best.score) {{
                        best = {{ otherId, axis, dist: gap, align, score }};
                    }}
                }};
                Object.keys(protboxMap).forEach(otherId => {{
                    if (otherId === movingId) return;
                    if (!sharesGroup(movingId, otherId)) return;
                    const other = protboxMap[otherId];
                    if (!other) return;
                    const otherWidth = other.width || 0;
                    const otherHeight = other.height || 0;
                    const otherCx = other.x + otherWidth / 2;
                    const otherCy = other.y + otherHeight / 2;
                    // Horizontal adjacency (moving left/right of other)
                    const horizOverlap = Math.abs(movingCy - otherCy) <= (movingHeight + otherHeight) / 2 + PROTBOX_SNAP_DISTANCE;
                    if (horizOverlap) {{
                        const distLeft = Math.abs((movingX + movingWidth) - other.x); // moving right edge to other left
                        const distRight = Math.abs(movingX - (other.x + otherWidth)); // moving left edge to other right
                        considerCandidate(distLeft, 'left-of', 'y', otherId, movingCx, movingCy, otherCx, otherCy);
                        considerCandidate(distRight, 'right-of', 'y', otherId, movingCx, movingCy, otherCx, otherCy);
                    }}
                    // Vertical adjacency (stacked)
                    const vertOverlap = Math.abs(movingCx - otherCx) <= (movingWidth + otherWidth) / 2 + PROTBOX_SNAP_DISTANCE;
                    if (vertOverlap) {{
                        const distAbove = Math.abs((movingY + movingHeight) - other.y); // moving bottom to other top
                        const distBelow = Math.abs(movingY - (other.y + otherHeight)); // moving top to other bottom
                        considerCandidate(distAbove, 'above', 'x', otherId, movingCx, movingCy, otherCx, otherCy);
                        considerCandidate(distBelow, 'below', 'x', otherId, movingCx, movingCy, otherCx, otherCy);
                    }}
                }});
                if (!best) return;
                let extraDX = 0, extraDY = 0;
                const target = protboxMap[best.otherId];
                const targetWidth = target.width || 0;
                const targetHeight = target.height || 0;
                let movingSide = null, targetSide = null;
                if (best.align === 'left-of') {{
                    extraDX = target.x - (movingX + movingWidth);
                    extraDY = (target.y + targetHeight / 2) - movingCy;
                    movingSide = 'East';
                    targetSide = 'West';
                }} else if (best.align === 'right-of') {{
                    extraDX = (target.x + targetWidth) - movingX;
                    extraDY = (target.y + targetHeight / 2) - movingCy;
                    movingSide = 'West';
                    targetSide = 'East';
                }} else if (best.align === 'above') {{
                    extraDY = target.y - (movingY + movingHeight);
                    extraDX = (target.x + targetWidth / 2) - movingCx;
                    movingSide = 'South';
                    targetSide = 'North';
                }} else if (best.align === 'below') {{
                    extraDY = (target.y + targetHeight) - movingY;
                    extraDX = (target.x + targetWidth / 2) - movingCx;
                    movingSide = 'North';
                    targetSide = 'South';
                }} else if (best.axis === 'x') {{
                    const targetCx = target.x + targetWidth / 2;
                    extraDX = targetCx - movingWidth / 2 - movingX;
                    movingSide = 'West';
                    targetSide = 'East';
                }} else {{
                    const targetCy = target.y + targetHeight / 2;
                    extraDY = targetCy - movingHeight / 2 - movingY;
                    movingSide = 'North';
                    targetSide = 'South';
                }}
                // block snapping if either side is already occupied by a different protbox
                if (!isSideFree(movingId, movingSide, best.otherId) || !isSideFree(best.otherId, targetSide, movingId)) {{
                    return;
                }}
                if (extraDX || extraDY) {{
                    const handleVisit = new Set();
                    const delta = translateProtbox(movingId, extraDX, extraDY, {{ rect, skipRectMove: false }}, handleVisit) || {{ dx: extraDX, dy: extraDY }};
                    propagateLinkedMove(movingId, delta.dx, delta.dy, new Set([movingId]), handleVisit);
                }}
                linkProtboxes(movingId, best.otherId, best.axis, movingSide, targetSide);
            }};
            const unsnapAndNudge = (protboxId) => {{
                if (!protboxId) return;
                const rect = draw.findOne(`[data-id="${{protboxId}}"]`);
                if (!rect) return;
                const axis = unlinkProtbox(protboxId);
                if (!axis) return;
                const dx = axis === 'x' ? PROTBOX_UNSNAP_OFFSET : 0;
                const dy = axis === 'y' ? PROTBOX_UNSNAP_OFFSET : 0;
                const mover = () => {{
                    const delta = translateProtbox(protboxId, dx, dy, {{ rect }}) || {{ dx, dy }};
                    propagateLinkedMove(protboxId, delta.dx, delta.dy);
                }};
                if (mkHistory) {{
                    mkHistory.captureInstantMove({{ type: 'prot-box', id: protboxId, protboxId }}, mover);
                }} else {{
                    mover();
                }}
            }};
            const bringPtmVisualsToFront = (shapeId) => {{
                if (!shapeId || !protboxGroup?.node) return;
                const labelId = shapeId.replace(/_shape$/, '') + '_label';
                const symbolId = shapeId.replace(/_shape$/, '') + '_symbol';
                const children = Array.from(protboxGroup.node.children || []);
                const related = children.filter((node) => node.getAttribute('data-ptm-shape-id') === shapeId);
                const companions = children.filter((node) => {{
                    const id = node.getAttribute('data-id');
                    return id === shapeId || id === labelId || id === symbolId;
                }});
                const unique = Array.from(new Set([...related, ...companions]));
                const rank = (node) => {{
                    const type = node.getAttribute('data-type') || '';
                    if (type === 'ptm-shape') return 0;
                    if (type === 'ptm-shape-segment') return 1;
                    if (type === 'ptm-shape-outline') return 2;
                    if (type === 'ptm-internal-symbol' || type === 'ptm-internal-label') return 3;
                    return 4;
                }};
                unique.sort((left, right) => rank(left) - rank(right));
                unique.forEach((node) => protboxGroup.node.appendChild(node));
            }};
            const moveSelectedElement = (deltaX, deltaY, pointerX = null, pointerY = null) => {{
                if (!selectedElement) return;
                const memberGroups = !activeGroupEditId ? groupsForEntry(selectedType, selectedId) : null;
                const isGroupDrag = selectionMap.size > 1 || (selectedType === 'group') || (memberGroups && memberGroups.size);
                if (!(selectedType === 'prot-box' && shiftKeyDown && activeDragProtboxId)) {{
                    clearAlignmentGuides();
                }}
                if (selectionMap.size > 1) {{
                    selectionMap.forEach(entry => {{
                        if (!entry || !entry.element) return;
                        if (entry.type === 'group') {{
                            moveGroupMembers(entry.id, deltaX, deltaY, {{ snap: false }});
                        }} else if (entry.type === 'prot-box') {{
                            const handleVisit = new Set();
                            const delta = translateProtbox(entry.id, deltaX, deltaY, {{ rect: entry.element, skipRectMove: false }}, handleVisit) || {{ dx: deltaX, dy: deltaY }};
                            propagateLinkedMove(entry.id, delta.dx, delta.dy, new Set([entry.id]), handleVisit);
                            if (!protboxDragInProgress) {{
                                cleanupBrokenLinks();
                            }}
                            if (!isGroupDrag && !(shiftKeyDown && activeDragProtboxId === entry.id)) {{
                                if (!protboxDragInProgress && shouldUseProtboxSnap(entry.id)) {{
                                    maybeSnapProtbox(entry.id, entry.element);
                                }}
                            }}
                            if (protboxDragInProgress) {{
                                markProtboxDirty(entry.id);
                            }} else {{
                                refreshGroupsForProtbox(entry.id);
                            }}
                        }} else if (entry.type === 'text-box') {{
                            const tb = findTextBlockByDomId(entry.id);
                            if (tb) {{
                                tb.x = toCoordinateNumber((tb.x || 0) + deltaX, 0);
                                tb.y = toCoordinateNumber((tb.y || 0) + deltaY, 0);
                                applyTextBoxLayout(entry.id, tb);
                            }} else {{
                                entry.element.dmove(deltaX, deltaY);
                                positionTextHandles(entry.id);
                            }}
                        }} else {{
                            entry.element.dmove(deltaX, deltaY);
                        }}
                    }});
                    return;
                }}
                const isCircle = selectedType === 'ptm-shape' || selectedType === 'arrow-start' || selectedType === 'arrow-end' || selectedType === 'arrow-mid' || (selectedElement && selectedElement.type === 'circle');
                let currentX = parseFloat(isCircle ? selectedElement.cx() : selectedElement.x() || 0);
                let currentY = parseFloat(isCircle ? selectedElement.cy() : selectedElement.y() || 0);
                let newX = currentX + deltaX, newY = currentY + deltaY;
                let arrowHandleContext = null;
                if (selectedType === 'arrow-start' || selectedType === 'arrow-end') {{
                    const arrowId = selectedId.replace(/_(start|end)$/, '');
                    const arrowElement = draw.find(`[data-id="${{arrowId}}"]`)[0];
                    const arrowData = getArrowById(arrowId);
                    arrowHandleContext = {{
                        arrowId,
                        arrowElement,
                        arrowData
                    }};
                    if (arrowElement) {{
                        if (pointerX != null && pointerY != null) {{
                            newX = pointerX;
                            newY = pointerY;
                        }}
                        arrowHandleContext.anchor = {{
                            x: Number(selectedType === 'arrow-start' ? arrowData?.x2 : arrowData?.x1) || 0,
                            y: Number(selectedType === 'arrow-start' ? arrowData?.y2 : arrowData?.y1) || 0,
                        }};
                    if (arrowData && arrowHandleContext.anchor) {{
                        const nearProtbox = isPointNearProtboxSnapZone(newX, newY, arrowData);
                            const nearArrow = arrowData.line === 'line' ? isPointNearArrowSnapZone(newX, newY, arrowId) : false;
                            if (!nearProtbox && !nearArrow) {{
                                const snappedPoint = snapPointToPreferredAxis({{ x: newX, y: newY }}, arrowHandleContext.anchor);
                                newX = snappedPoint.x;
                                newY = snappedPoint.y;
                            }}
                        }}
                    }}
                }}
                if (selectedType === 'group') {{
                    moveGroupMembers(selectedId, deltaX, deltaY, {{ snap: false }});
                    return;
                }}
                if (selectedType === 'prot-box' && shouldUseProtboxAlignmentSnap(selectedProtboxId)) {{
                    const w = selectedElement.width ? selectedElement.width() : 0;
                    const h = selectedElement.height ? selectedElement.height() : 0;
                    const movingRect = {{ x: newX, y: newY, width: w, height: h }};
                    const snap = findAlignmentSnap(selectedProtboxId, movingRect);
                    clearAlignmentGuides();
                    if (snap) {{
                        deltaX += snap.dx;
                        deltaY += snap.dy;
                        newX += snap.dx;
                        newY += snap.dy;
                        (snap.guides || []).forEach(g => addAlignmentGuide(g.x1, g.y1, g.x2, g.y2));
                    }}
                }}
                if (selectedType === 'prot-box' && bookmarkKey !== 'ks' && protboxInAnyGroup(selectedId) && !activeGroupEditId) {{
                    const members = allMembersForEntry('prot-box', selectedId);
                    const visitedHandles = new Set();
                    members.forEach(m => {{
                    if (!m) return;
                    if (m.type === 'prot-box') {{
                        const pid = normalizeProtboxId(m.id);
                        const rect = draw.findOne(`[data-id="${{pid}}"]`);
                        const delta = translateProtbox(pid, deltaX, deltaY, {{ rect, skipRectMove: false }}, visitedHandles) || {{ dx: deltaX, dy: deltaY }};
                        propagateLinkedMove(pid, delta.dx, delta.dy, new Set([pid]), visitedHandles);
                    }} else if (m.type === 'text-box') {{
                        const tb = findTextBlockByDomId(m.id);
                        if (tb) {{
                            tb.x = toCoordinateNumber((tb.x || 0) + deltaX, 0);
                            tb.y = toCoordinateNumber((tb.y || 0) + deltaY, 0);
                            applyTextBoxLayout(m.id, tb);
                            }} else {{
                                const grp = draw.findOne(`[data-id="${{m.id}}"]`);
                                if (grp) grp.dmove(deltaX, deltaY);
                                positionTextHandles(m.id);
                            }}
                        }} else if (m.type === 'compound' || m.type === 'figure-key') {{
                            const grp = draw.findOne(`[data-id="${{m.id}}"]`);
                            if (grp) grp.dmove(deltaX, deltaY);
                        }} else if (m.type === 'arrow') {{
                            translateArrowByDelta(m.id, deltaX, deltaY);
                        }}
                    }});
                    members.forEach(m => {{
                        if (m.type === 'prot-box') refreshGroupsForProtbox(normalizeProtboxId(m.id));
                    }});
                    return;
                }}
                if (selectedType === 'text-box') {{
                    const tb = findTextBlockByDomId(selectedId);
                    if (tb) {{
                        tb.x = toCoordinateNumber((tb.x || 0) + deltaX, 0);
                        tb.y = toCoordinateNumber((tb.y || 0) + deltaY, 0);
                        applyTextBoxLayout(selectedId, tb);
                    }}
                    return;
                }}
                if (selectedType === 'arrow') {{
                    const arrowId = selectedId;
                    const arrow = getArrowById(arrowId);
                    arrow.x1 = Number(arrow.x1 || 0) + deltaX;
                    arrow.y1 = Number(arrow.y1 || 0) + deltaY;
                    arrow.x2 = Number(arrow.x2 || 0) + deltaX;
                    arrow.y2 = Number(arrow.y2 || 0) + deltaY;
                    if (isArrowBent(arrow)) {{
                        const cp = ensureArrowControlState(arrow);
                        arrow.control_points = [{{
                            x: Number(cp?.x || 0) + deltaX,
                            y: Number(cp?.y || 0) + deltaY,
                        }}];
                    }}
                    refreshArrowGeometry(arrowId);
                    ['1', '2'].forEach(num => {{
                        const attachedKey = `attached_arrow_${{num}}`;
                        const endKey = `attached_end_${{num}}`;
                        if (arrow[attachedKey]) {{
                            const masterId = arrow[attachedKey];
                            const masterEnd = arrow[endKey];
                            const masterArrow = getArrowById(masterId);
                            if (!masterArrow) return;
                            if (masterEnd === 'start') {{
                                masterArrow.x1 = Number(masterArrow.x1 || 0) + deltaX;
                                masterArrow.y1 = Number(masterArrow.y1 || 0) + deltaY;
                            }} else {{
                                masterArrow.x2 = Number(masterArrow.x2 || 0) + deltaX;
                                masterArrow.y2 = Number(masterArrow.y2 || 0) + deltaY;
                            }}
                            if (isArrowBent(masterArrow)) {{
                                const cp = ensureArrowControlState(masterArrow);
                                masterArrow.control_points = [{{
                                    x: Number(cp?.x || 0) + deltaX,
                                    y: Number(cp?.y || 0) + deltaY,
                                }}];
                            }}
                            refreshArrowGeometry(masterId);
                            updateAttachedArrows(masterId, masterEnd);
                        }}
                    }});
                    updateAttachedArrows(arrowId, 'start');
                    updateAttachedArrows(arrowId, 'end');
                }} else if (selectedType === 'arrow-mid') {{
                    const arrowId = selectedId.replace(/_mid$/, '');
                    const arrow = getArrowById(arrowId);
                    if (arrow && pointerX != null && pointerY != null) {{
                        setArrowBentState(arrow, true, {{ x: pointerX, y: pointerY }});
                        refreshArrowGeometry(arrowId);
                        updateAttachedArrows(arrowId, 'start');
                        updateAttachedArrows(arrowId, 'end');
                    }}
                }} else if (isCircle) {{
                    // compute the normal target from the delta
                    let targetX = newX;
                    let targetY = newY;
                    
                    // Live snap using pointer coords (if available)
                    if (pointerX != null && pointerY != null) {{
                      const snaps = protboxSnapPoints[selectedProtboxId];
                      if (snaps) {{
                        // find nearest snap key
                        let nearestKey = null;
                        let nearestDist = Infinity;
                        for (const key in snaps) {{
                          const sp = snaps[key];
                          const d = Math.hypot(pointerX - sp.x, pointerY - sp.y);
                          if (d < nearestDist) {{ nearestDist = d; nearestKey = key; }}
                        }}
                    
                        // release snap if pointer leaves the active point
                        if (activeSnapKey) {{
                          const sp = snaps[activeSnapKey];
                          if (!sp || Math.hypot(pointerX - sp.x, pointerY - sp.y) > ptmSnapRadius) {{
                            activeSnapKey = null;
                          }}
                        }}
                    
                        // acquire snap if close enough
                        if (!activeSnapKey && nearestKey && nearestDist <= ptmSnapRadius) {{
                          activeSnapKey = nearestKey;
                        }}
                    
                        // apply snap position
                        if (activeSnapKey) {{
                          const sp = snaps[activeSnapKey];
                          targetX = sp.x;
                          targetY = sp.y;
                        }}
                      }}
                    }}  
                    // Move the PTM to the final (possibly snapped) spot
                    const appliedDX = targetX - currentX;
                    const appliedDY = targetY - currentY;
                    selectedElement.cx(targetX).cy(targetY);
                    if (activeSnapKey) {{
                        selectedElement.attr('data-pos-key', activeSnapKey);
                    }} else {{
                        selectedElement.attr('data-pos-key', null);
                        try {{ selectedElement.node.removeAttribute('data-pos-key'); }} catch (ignore) {{}}
                    }}
                    
                    // Make the labels/symbols follow the *actual* applied movement (including snap)
                    deltaX = appliedDX;
                    deltaY = appliedDY;
                    }} else {{
                        if (selectedType !== 'prot-box') {{
                            selectedElement.move(newX, newY);
                        }}
                    }}
                if (selectedType === 'prot-box' && selectedProtboxId) {{
                    const handleVisit = new Set();
                    const delta = translateProtbox(selectedProtboxId, deltaX, deltaY, {{ rect: selectedElement, skipRectMove: false }}, handleVisit) || {{ dx: deltaX, dy: deltaY }};
                    propagateLinkedMove(selectedProtboxId, delta.dx, delta.dy, new Set([selectedProtboxId]), handleVisit);
                    cleanupBrokenLinks();
                    const snapAllowed = shouldUseProtboxSnap(selectedProtboxId);
                    if (snapAllowed) {{
                        maybeSnapProtbox(selectedProtboxId, selectedElement);
                    }}
                }}
                if (selectedType === 'ptm-shape') {{
                    const baseId = selectedId.replace('_shape', '');
                    const segmentElements = draw.find(`[data-ptm-shape-id="${{selectedId}}"]`) || [];
                    const labelElement = draw.find(`[data-id="${{baseId}}_label"]`)[0];
                    const symbolElement = draw.find(`[data-id="${{baseId}}_symbol"]`)[0];
                    segmentElements.forEach((segmentEl) => {{
                        if (segmentEl === selectedElement) return;
                        try {{ segmentEl.dmove(deltaX, deltaY); }} catch (segmentMoveErr) {{}}
                    }});
                    if (labelElement) labelElement.move(parseFloat(labelElement.x() || 0) + deltaX, parseFloat(labelElement.y() || 0) + deltaY);
                    if (symbolElement) symbolElement.move(parseFloat(symbolElement.x() || 0) + deltaX, parseFloat(symbolElement.y() || 0) + deltaY);
                    const meta = parsePtmElementId(selectedId);
                    const prot = meta ? (proteinData[meta.uniprot] || {{}}) : null;
                    const ptm = meta && prot.PTMs ? prot.PTMs[meta.ptmKey] : null;
                    if (meta && ptm && selectedProtboxId) {{
                        syncPtmShapeSegments(selectedProtboxId, selectedId, ptm, selectedElement);
                        bringPtmVisualsToFront(selectedId);
                    }}
                }}
                if (selectedType === 'arrow-start' || selectedType === 'arrow-end') {{
                    const context = arrowHandleContext;
                    const arrowId = context?.arrowId || selectedId.replace(/_(start|end)$/, '');
                    const arrowData = context?.arrowData || getArrowById(arrowId);
                    if (arrowData) {{
                        selectedElement?.cx(newX).cy(newY); // keep handle with cursor/snap
                        if (selectedType === 'arrow-start') {{
                            arrowData.x1 = Number(newX || 0);
                            arrowData.y1 = Number(newY || 0);
                        }} else {{
                            arrowData.x2 = Number(newX || 0);
                            arrowData.y2 = Number(newY || 0);
                        }}
                        if (!isArrowBent(arrowData)) {{
                            arrowData.control_points = [];
                        }}
                        refreshArrowGeometry(arrowId);
                    }}
                }} else if (selectedType === 'arrow-mid') {{
                    const arrowId = selectedId.replace(/_mid$/, '');
                    const arrowData = getArrowById(arrowId);
                    if (arrowData) {{
                        selectedElement?.cx(newX).cy(newY);
                        setArrowBentState(arrowData, true, {{ x: Number(newX || 0), y: Number(newY || 0) }});
                        refreshArrowGeometry(arrowId);
                    }}
                }}
            }};
            const makeDraggable = (element, type, id, protboxId = null) => {{
                let isDragging = false;
                let prevPointX, prevPointY;
                let multiMoveBefore = null;
                let pendingPoint = null;
                let dragFrameId = null;
                const flushPendingDrag = () => {{
                    if (!pendingPoint) {{
                        dragFrameId = null;
                        return;
                    }}
                    const point = pendingPoint;
                    pendingPoint = null;
                    const deltaX = point.x - prevPointX;
                    const deltaY = point.y - prevPointY;
                    prevPointX = point.x;
                    prevPointY = point.y;
                    if (deltaX !== 0 || deltaY !== 0) {{
                        moveSelectedElement(deltaX, deltaY, point.x, point.y);
                    }}
                    dragFrameId = pendingPoint && isDragging
                        ? window.requestAnimationFrame(flushPendingDrag)
                        : null;
                }};
                element.node.style.cursor = 'pointer';
                element.node.addEventListener('mousedown', e => {{
                    if (e.button === 2) {{
                        return;
                    }}
                    e.preventDefault();
                    e.stopPropagation();
                    if (type === 'text-box' && isTextEditing && activeTextEditorId === id) {{
                        return;
                    }}
                    if (type === 'text-box' && isTextEditing && activeTextEditorId && activeTextEditorId !== id) {{
                        exitTextEditMode(true);
                    }}
                    if (type !== 'text-box' && isTextEditing) {{
                        exitTextEditMode(true);
                    }}
                    const modifierDown = e.ctrlKey || e.metaKey;
                    const additiveSelect = !!modifierDown;
                    let selectTarget = element;
                    let selectType = type;
                    let selectId = id;
                    let selectProtbox = protboxId;
                    if (additiveSelect && (type === 'ptm-shape' || type === 'ptm-label' || type === 'ptm-symbol') && protboxId) {{
                        selectType = 'prot-box';
                        selectId = protboxId;
                        selectProtbox = protboxId;
                        const pbRect = draw.findOne(`[data-id="${{protboxId}}"]`);
                        if (pbRect) selectTarget = pbRect;
                    }} else if (type === 'text-box') {{
                        const grp = draw.findOne('[data-id="' + id + '"]');
                        if (grp) selectTarget = grp;
                    }}
                    selectElement(selectTarget, selectType, selectId, selectProtbox, {{ additive: additiveSelect, toggle: additiveSelect }});
                    if (selectType === 'text-box') {{
                        ensureTextHandles(selectId, findTextBlockByDomId(selectId));
                        toggleTextHandles(selectId, true);
                    }}
                    if (additiveSelect) {{
                        isDragging = false;
                        activeDragProtboxId = null;
                        multiMoveBefore = null;
                        return;
                    }}
                    isDragging = true;
                    suppressHoverTooltips = true;
                    hideTooltipNow();
                    if (type === 'prot-box' || type === 'group') {{
                        protboxDragInProgress = true;
                    }}
                    if (type === 'prot-box') {{
                        activeDragProtboxId = protboxId || id;
                    }}
                    if (mkHistory && (selectionMap.size > 1 || type === 'group')) {{
                        multiMoveBefore = [];
                        if (type === 'group') {{
                            collectMembersForGroup(id).forEach(member => {{
                                if (!member || !trackableMoveTypes.has(member.type)) return;
                                const el = ensureElementForId(member.id);
                                const before = captureElementPosition(el, member.type);
                                if (!before) return;
                                const snap = {{
                                    id: member.id,
                                    type: member.type,
                                    protboxId: member.type === 'prot-box' ? member.id : null,
                                    before
                                }};
                                if (snap.protboxId) {{
                                    snap.attached = {{ before: captureAttachedArrowSnapshots(snap.protboxId) }};
                                }}
                                multiMoveBefore.push(snap);
                            }});
                        }} else {{
                            selectionMap.forEach(entry => {{
                                if (!entry || !trackableMoveTypes.has(entry.type)) return;
                                const el = ensureElementForId(entry.id);
                                const before = captureElementPosition(el, entry.type);
                                if (!before) return;
                                const snap = {{
                                    id: entry.id,
                                    type: entry.type,
                                    protboxId: entry.protboxId || (entry.type === 'prot-box' ? entry.id : null),
                                    before
                                }};
                                if (snap.protboxId && snap.type === 'prot-box') {{
                                    snap.attached = {{ before: captureAttachedArrowSnapshots(snap.protboxId) }};
                                }}
                                multiMoveBefore.push(snap);
                            }});
                        }}
                    }} else {{
                        multiMoveBefore = null;
                    }}
                    const point = draw.point(e.clientX, e.clientY);
                    prevPointX = point.x;
                    prevPointY = point.y;
                    pendingPoint = null;
                    if (dragFrameId !== null) {{
                        window.cancelAnimationFrame(dragFrameId);
                        dragFrameId = null;
                    }}
                    if (mkHistory && trackableMoveTypes.has(type) && !multiMoveBefore && !(selectionMap.size > 1 || type === 'group')) {{
                        mkHistory.beginMoveSession({{
                            element,
                            type,
                            id,
                            protboxId: protboxId || (type === 'prot-box' ? id : (type.startsWith('ptm-') ? selectedProtboxId : null))
                        }});
                    }}
                }});
                const dragging = e => {{
                    if (!isDragging) return;
                    e.preventDefault();
                    e.stopPropagation();
                    const point = draw.point(e.clientX, e.clientY);
                    pendingPoint = point;
                    if (dragFrameId === null) {{
                        dragFrameId = window.requestAnimationFrame(flushPendingDrag);
                    }}
                }};
                const endDragging = e => {{
                    if (!isDragging) return;
                    if (dragFrameId !== null) {{
                        window.cancelAnimationFrame(dragFrameId);
                        dragFrameId = null;
                    }}
                    flushPendingDrag();
                    isDragging = false;
                    suppressHoverTooltips = false;
                    if (mkHistory && multiMoveBefore && (selectionMap.size > 1 || type === 'group')) {{
                        const items = [];
                        multiMoveBefore.forEach(prev => {{
                            const el = ensureElementForId(prev.id);
                            const after = captureElementPosition(el, prev.type);
                            if (!after || !positionsDiffer(prev.before, after)) return;
                            const item = {{
                                id: prev.id,
                                type: prev.type,
                                protboxId: prev.protboxId || null,
                                before: prev.before,
                                after
                            }};
                            if (prev.attached && prev.attached.before && prev.protboxId && prev.type === 'prot-box') {{
                                item.attached = {{
                                    before: prev.attached.before,
                                    after: captureAttachedArrowSnapshots(prev.protboxId)
                                }};
                            }}
                            items.push(item);
                        }});
                        if (items.length) {{
                            const entry = {{
                                kind: 'multi-move',
                                items
                            }};
                            entry.handlers = {{
                                undo: () => mkHistory.runWithoutRecording(() => {{
                                    items.slice().reverse().forEach(it => applyPositionForEntry(it, 'before'));
                                }}),
                                redo: () => mkHistory.runWithoutRecording(() => {{
                                    items.forEach(it => applyPositionForEntry(it, 'after'));
                                }})
                            }};
                            mkHistory.recordAction(entry);
                        }}
                        multiMoveBefore = null;
                    }}
                    if (type === 'prot-box') {{
                        activeDragProtboxId = null;
                        clearAlignmentGuides();
                    }}
                    if (type === 'prot-box' && selectedProtboxId && shouldUseProtboxSnap(selectedProtboxId)) {{
                        maybeSnapProtbox(selectedProtboxId, selectedElement);
                    }}
                    if (protboxDragInProgress) {{
                        protboxDragInProgress = false;
                        cleanupBrokenLinks();
                        flushDirtyProtboxes();
                    }}
                    if (mkHistory && trackableMoveTypes.has(type) && !multiMoveBefore && !(selectionMap.size > 1 || type === 'group')) {{
                        mkHistory.finalizeMoveSession();
                    }}
                    let currentX, currentY;
                    if (selectedType === 'arrow-start' || selectedType === 'arrow-end') {{
                        const arrowId = selectedId.replace(/_(start|end)$/, '');
                        const end = selectedType.replace('arrow-', '');
                        const handle = selectedType === 'arrow-start' ? arrowHandleGroups[arrowId]?.startHandle : arrowHandleGroups[arrowId]?.endHandle;
                        const arrow = getArrowById(arrowId);
                        const snapped = updateArrowAttachments(arrowId, end, handle.cx(), handle.cy());
                        if (snapped.isSnapped) {{
                            if (arrow) {{
                                if (snapped.protbox_id) {{
                                    arrow.protbox_id = snapped.protbox_id;
                                    arrow.side = snapped.side;
                                }} else if (snapped.arrow_id) {{
                                    arrow.attached_arrow = snapped.arrow_id;
                                    arrow.attached_end = snapped.arrow_end;
                                }}
                            }}
                        }}
                        updateAttachedArrows(arrowId, end);
                        if (handle) {{
                        }}
                        const lineEl = draw.findOne(`[data-id="${{arrowId}}"]`);
                        if (arrow && lineEl) {{
                            arrow.x1 = Number(arrow.x1 || handle.cx());
                            arrow.y1 = Number(arrow.y1 || handle.cy());
                            arrow.x2 = Number(arrow.x2 || handle.cx());
                            arrow.y2 = Number(arrow.y2 || handle.cy());
                            if (!isArrowBent(arrow)) {{
                                arrow.control_points = [];
                            }}
                            refreshArrowGeometry(arrowId);
                        }}
                        if (arrow && getArrowBaseType(arrow) === 'inhibition') {{
                            const endSide = end === 'end' ? arrow.protbox_id_2_side : arrow.protbox_id_1_side;
                            const protboxId = end === 'end' ? arrow.protbox_id_2 : arrow.protbox_id_1;
                            if (endSide && protboxId) {{
                                updateArrowPositions(protboxId, endSide);
                            }}
                        }}
                    }} else if (selectedType === 'arrow-mid') {{
                        const arrowId = selectedId.replace(/_mid$/, '');
                        const arrow = getArrowById(arrowId);
                        if (arrow) {{
                            refreshArrowGeometry(arrowId);
                        }}
                    }} else if (selectedType === 'arrow') {{
                        const arrowId = selectedId;
                        const startHandle = arrowHandleGroups[arrowId]?.startHandle;
                        const endHandle = arrowHandleGroups[arrowId]?.endHandle;
                        if (startHandle && endHandle) {{
                        }}
                }} else if (selectedType === 'group') {{
                    const ids = collectProtboxesForGroup(selectedId);
                    ids.forEach(pid => {{
                        const rect = draw.findOne(`[data-id="${{pid}}"]`);
                        if (!rect) return;
                        const payload = {{ type: 'prot-box', id: pid, x: parseFloat(rect.x() || 0), y: parseFloat(rect.y() || 0), protbox_id: pid }};
                        Shiny?.setInputValue('element_moved', payload, {{ priority: 'event' }});
                        refreshGroupsForProtbox(pid);
                    }});
                }} else {{
                    const isCircle = (selectedType === 'ptm-shape' && selectedElement && selectedElement.type === 'circle');
                    const rawX = selectedElement ? (isCircle ? selectedElement.cx() : selectedElement.x()) : 0;
                    const rawY = selectedElement ? (isCircle ? selectedElement.cy() : selectedElement.y()) : 0;
                    currentX = parseFloat(rawX || 0);
                    currentY = parseFloat(rawY || 0);
                    let reportedY = currentY;
                    if (selectedType === 'ptm-label' || selectedType === 'ptm-symbol') {{
                        const usesCenterBaseline = selectedElement?.attr && String(selectedElement.attr('dominant-baseline') || '') === 'central';
                        reportedY = usesCenterBaseline ? currentY : currentY - textOffsetY;
                    }}
                    const eventPayload = {{ type: selectedType, id: selectedId, x: currentX, y: reportedY }};
                    if (selectedType === 'text-box') {{
                        const tb = findTextBlockByDomId(selectedId);
                        if (tb) {{
                            currentX = toCoordinateNumber(tb.x, currentX);
                            reportedY = toCoordinateNumber(tb.y, reportedY);
                            eventPayload.x = currentX;
                            eventPayload.y = reportedY;
                            if (tb.width !== undefined) eventPayload.width = tb.width;
                            if (tb.height !== undefined) eventPayload.height = tb.height;
                        }}
                    }}
                    if (selectedProtboxId) {{
                        eventPayload.protbox_id = selectedProtboxId;
                    }}
                    if (selectedType === 'ptm-shape') {{
                        const ptmCenter = getPtmShapeCenter(selectedElement);
                        eventPayload.placement_pinned = true;
                        eventPayload.x = ptmCenter.x;
                        eventPayload.y = ptmCenter.y;
                        const posKeyAttr = selectedElement?.attr ? selectedElement.attr('data-pos-key') : null;
                        if (posKeyAttr) {{
                            eventPayload.ptm_position = posKeyAttr;
                        }}
                    }}
                    if (selectedType === 'ptm-label') {{
                        eventPayload.label_centering = resolveLabelCenteringFromElement(selectedElement);
                        eventPayload.label_manual = true;
                    }}
                    Shiny?.setInputValue('element_moved', eventPayload, {{ priority: 'event' }});
                    if (selectedType === 'ptm-shape') {{
                        updateHandleDists(selectedProtboxId);
                        if (selectedProtboxId in attachments) {{
                            Object.keys(attachments[selectedProtboxId]).forEach(side => updateArrowPositions(selectedProtboxId, side));
                        }}
                    }}
                    if (selectedType === 'ptm-shape' || selectedType === 'ptm-label' || selectedType === 'ptm-symbol') {{
                        const meta = parsePtmElementId(selectedId);
                        if (meta && selectedProtboxId) {{
                            const overridePayload = {{}};
                            if (selectedType === 'ptm-shape') {{
                                overridePayload.shape_x = eventPayload.x;
                                overridePayload.shape_y = eventPayload.y;
                                overridePayload.ptm_position = eventPayload.ptm_position || null;
                                overridePayload.placement_automatic = false;
                            }} else if (selectedType === 'ptm-label') {{
                                overridePayload.label_x = currentX;
                                overridePayload.label_y = reportedY;
                                overridePayload.label_centering = eventPayload.label_centering || resolveLabelCenteringFromElement(selectedElement);
                                overridePayload.label_manual = true;
                            }} else if (selectedType === 'ptm-symbol') {{
                                overridePayload.symbol_x = currentX;
                                overridePayload.symbol_y = reportedY;
                            }}
                            recordPtmOverride(selectedProtboxId, meta.uniprot, meta.ptmKey, overridePayload);
                        }}
                    }}
                    activeSnapKey = null;
                }}
                }};
                document.addEventListener('mousemove', dragging);
                document.addEventListener('mouseup', endDragging);
            }};
            const removeElementByDataId = (elementId) => {{
                if (!elementId) return;
                try {{
                    const node = draw.find(`[data-id="${{elementId}}"]`)[0];
                    if (node) {{
                        node.remove();
                    }}
                }} catch (err) {{}}
            }};
            const cleanupProtboxAttachmentsForArrow = (arrowId) => {{
                Object.keys(attachments).forEach(pbId => {{
                    const perSide = attachments[pbId];
                    if (!perSide) return;
                    Object.keys(perSide).forEach(side => {{
                        perSide[side] = perSide[side].filter(entry => entry && entry.arrowId !== arrowId);
                        if (!perSide[side].length) delete perSide[side];
                    }});
                    if (!Object.keys(perSide).length) delete attachments[pbId];
                }});
            }};
            const ensureArrowHandle = (arrowId, whichEnd) => {{
                const handleKey = whichEnd === 'start' ? 'startHandle' : 'endHandle';
                arrowHandleGroups[arrowId] = arrowHandleGroups[arrowId] || {{}};
                if (arrowHandleGroups[arrowId][handleKey]) return;
                const arrow = getArrowById(arrowId);
                if (!arrow) return;
                const cx = Number(whichEnd === 'start' ? arrow.x1 : arrow.x2) || 0;
                const cy = Number(whichEnd === 'start' ? arrow.y1 : arrow.y2) || 0;
                const handleId = `${{arrowId}}_${{whichEnd}}`;
                const handle = handleGroup.circle(6).cx(cx).cy(cy).fill('red').stroke({{ color: 'black', width: 1 }}).attr({{ 'data-id': handleId, 'data-type': whichEnd === 'start' ? 'arrow-start' : 'arrow-end' }}).hide();
                arrowHandleGroups[arrowId][handleKey] = handle;
                makeDraggable(handle, whichEnd === 'start' ? 'arrow-start' : 'arrow-end', handleId);
            }};
            function ensureArrowHandleGroup(arrowId) {{
                if (!arrowId) return arrowHandleGroups[arrowId] || null;
                arrowHandleGroups[arrowId] = arrowHandleGroups[arrowId] || {{}};
                const group = arrowHandleGroups[arrowId];
                const arrow = getArrowById(arrowId);
                if (!arrow) return group;
                const openArrowMenuLazy = (evt) => {{
                    const additive = evt && (evt.ctrlKey || evt.metaKey);
                    const hitbox = draw.findOne(`[data-id="${{arrowId}}_hit"]`) || draw.findOne(`[data-id="${{arrowId}}"]`);
                    selectElement(hitbox, 'arrow', arrowId, null, {{ additive, toggle: additive }});
                    if (shouldShowGroupMenu('arrow', arrowId)) {{
                        showGroupingMenu(evt, {{ mode: 'create' }});
                        return;
                    }}
                    showArrowMenu(evt, arrowId);
                }};
                const x1 = Number(arrow.x1 || 0);
                const y1 = Number(arrow.y1 || 0);
                const x2 = Number(arrow.x2 || 0);
                const y2 = Number(arrow.y2 || 0);
                if (!arrow.attached_arrow_1 && !group.startHandle) {{
                    const startId = arrowId + '_start';
                    group.startHandle = handleGroup.circle(6).cx(x1).cy(y1).fill('red').stroke({{ color: 'black', width: 1 }}).attr({{ 'data-id': startId, 'data-type': 'arrow-start' }}).hide();
                    makeDraggable(group.startHandle, 'arrow-start', startId);
                }}
                if (!arrow.attached_arrow_2 && !group.endHandle) {{
                    const endId = arrowId + '_end';
                    group.endHandle = handleGroup.circle(6).cx(x2).cy(y2).fill('red').stroke({{ color: 'black', width: 1 }}).attr({{ 'data-id': endId, 'data-type': 'arrow-end' }}).hide();
                    makeDraggable(group.endHandle, 'arrow-end', endId);
                }}
                if (!group.midHandle) {{
                    const midPoint = getArrowMidpoint(arrow);
                    group.midHandle = handleGroup.circle(5.5).cx(Number(midPoint.x || 0)).cy(Number(midPoint.y || 0)).fill(isArrowBent(arrow) ? '#2563eb' : '#94a3b8').stroke({{ color: 'white', width: 1.1 }}).attr({{ 'data-id': arrowId + '_mid', 'data-type': 'arrow-mid', 'data-arrow-id': arrowId }}).hide();
                    makeDraggable(group.midHandle, 'arrow-mid', arrowId + '_mid');
                    if (group.midHandle.node) group.midHandle.node.addEventListener('contextmenu', openArrowMenuLazy);
                }}
                if (!group.headHitbox) {{
                    group.headHitbox = handleGroup.circle(18).cx(x2).cy(y2).fill({{ color: 'transparent', opacity: 0 }}).stroke({{ color: 'transparent', width: 0 }}).attr({{ 'data-id': arrowId + '_head_hit', 'data-type': 'arrow-hitbox', 'data-arrow-id': arrowId }});
                    group.headHitbox.node.addEventListener('mousedown', () => {{
                        suppressNextBackgroundClick = true;
                    }});
                    group.headHitbox.node.addEventListener('contextmenu', openArrowMenuLazy);
                    makeDraggable(group.headHitbox, 'arrow', arrowId);
                }}
                refreshArrowGeometry(arrowId);
                bringArrowControlsToFront(arrowId);
                return group;
            }}
            const detachDependentArrows = (arrowId) => {{
                const dependents = attachedBy[arrowId];
                if (!dependents) return;
                ['start', 'end'].forEach(endType => {{
                    (dependents[endType] || []).forEach(slaveInfo => {{
                        const slaveId = slaveInfo.slave;
                        const slaveArrow = getArrowById(slaveId);
                        if (!slaveArrow) return;
                        const slot = slaveInfo.slaveEnd === 'start' ? '1' : '2';
                        delete slaveArrow[`attached_arrow_${{slot}}`];
                        delete slaveArrow[`attached_end_${{slot}}`];
                        ensureArrowHandle(slaveId, slaveInfo.slaveEnd);
                    }});
                }});
            }};
            const pruneAttachedByReferences = (arrowId) => {{
                Object.keys(attachedBy).forEach(masterId => {{
                    ['start', 'end'].forEach(endType => {{
                        if (attachedBy[masterId]?.[endType]) {{
                            attachedBy[masterId][endType] = attachedBy[masterId][endType].filter(s => s.slave !== arrowId);
                            if (!attachedBy[masterId][endType].length) delete attachedBy[masterId][endType];
                        }}
                    }});
                    if (attachedBy[masterId] && !Object.keys(attachedBy[masterId]).length) {{
                        delete attachedBy[masterId];
                    }}
                }});
            }};
            const detachArrowsFromProtbox = (targetId) => {{
                if (!targetId) return [];
                const detachedArrowPayloads = [];
                const processed = new Set();
                const detachArrowEnd = (arrowId, arrow, endType, arrowIndex, sideHint = null) => {{
                    if (!arrowId || !arrow) return;
                    const key = `${{arrowId}}_${{endType}}`;
                    if (processed.has(key)) return;
                    processed.add(key);
                    const coordKeyX = endType === 'start' ? 'x1' : 'x2';
                    const coordKeyY = endType === 'start' ? 'y1' : 'y2';
                    const pbIndex = endType === 'start' ? '1' : '2';
                    const pbField = `protbox_id_${{pbIndex}}`;
                    const sideField = `${{pbField}}_side`;
                    const prevSide = arrow[sideField] || sideHint || null;
                    if (normalizeProtboxId(arrow[pbField]) !== targetId) {{
                        delete arrow[pbField];
                        delete arrow[sideField];
                    }}
                    const arrowElement = draw.find(`[data-id="${{arrowId}}"]`)[0];
                    let coordX = Number(arrow[coordKeyX]) || 0;
                    let coordY = Number(arrow[coordKeyY]) || 0;
                    if (arrowElement) {{
                        const attrX = arrowElement.attr(endType === 'start' ? 'x1' : 'x2');
                        const attrY = arrowElement.attr(endType === 'start' ? 'y1' : 'y2');
                        const attrXNum = Number(attrX);
                        const attrYNum = Number(attrY);
                        if (Number.isFinite(attrXNum)) coordX = attrXNum;
                        if (Number.isFinite(attrYNum)) coordY = attrYNum;
                    }}
                    arrow[coordKeyX] = coordX;
                    arrow[coordKeyY] = coordY;
                    delete arrow[pbField];
                    delete arrow[sideField];
                    ensureArrowHandle(arrowId, endType);
                    const handleKey = endType === 'start' ? 'startHandle' : 'endHandle';
                    const handle = arrowHandleGroups[arrowId]?.[handleKey];
                    if (handle) handle.cx(coordX).cy(coordY);
                    detachedArrowPayloads.push({{
                        arrow_id: arrowId,
                        arrow_index: arrowIndex,
                        end: endType,
                        x: coordX,
                        y: coordY,
                        protbox_id: targetId,
                        side: prevSide
                    }});
                }};
                const targetAttachments = attachments[targetId];
                if (targetAttachments) {{
                    Object.keys(targetAttachments).forEach(side => {{
                        const entries = targetAttachments[side] || [];
                        entries.forEach(entry => {{
                            const {{ arrow, arrowId, type }} = entry || {{}};
                            if (!arrow || !arrowId) return;
                            const arrowIndex = parseArrowIndex(arrowId);
                            const endType = type === 'end' ? 'end' : 'start';
                            detachArrowEnd(arrowId, arrow, endType, arrowIndex, side);
                        }});
                    }});
                    delete attachments[targetId];
                }}
                try {{
                    arrows.forEach((arrow, index) => {{
                        if (!arrow) return;
                        const arrowId = arrowIdFromIndex(index);
                        if (!arrowId) return;
                        ['start', 'end'].forEach(endType => {{
                            const pbIndex = endType === 'start' ? '1' : '2';
                            const pbField = `protbox_id_${{pbIndex}}`;
                            const sideField = `${{pbField}}_side`;
                            if (normalizeProtboxId(arrow[pbField]) === targetId) {{
                                detachArrowEnd(arrowId, arrow, endType, index, arrow[sideField]);
                            }}
                        }});
                    }});
                }} catch (err) {{
                    console.warn('Unable to detach arrows for protbox', targetId, err);
                }}
                return detachedArrowPayloads;
            }};
            const updateArrowVisual = (arrowId) => {{
                const arrow = getArrowById(arrowId);
                const line = draw.findOne(`[data-id="${{arrowId}}"]`);
                const hit = draw.findOne(`[data-id="${{arrowId}}_hit"]`);
                let head = draw.findOne(`[data-id="${{arrowId}}_head"]`);
                if (!arrow || !line) return;
                const type = arrow.line || 'arrow';
                const baseType = getArrowBaseType(arrow);
                const arrowColor = arrow.color || 'black';
                const strokeOpts = {{ color: arrowColor, width: 1 }};
                if (type.startsWith('dashed') || arrow.dashed) strokeOpts.dasharray = '5,5'; else strokeOpts.dasharray = null;
                line.attr('data-line-type', type);
                line.stroke(strokeOpts);
                if (strokeOpts.dasharray) {{
                    line.attr('stroke-dasharray', strokeOpts.dasharray);
                }} else {{
                    line.attr('stroke-dasharray', null);
                }}
                if (hit) hit.stroke({{ color: 'transparent', width: parseFloat(hit.attr('stroke-width') || 22) }});
                if (head) {{ try {{ head.remove(); }} catch (err) {{}} head = null; }}
                const x2 = Number(arrow.x2 || 0);
                const y2 = Number(arrow.y2 || 0);
                const arrowSize = 5;
                if (baseType === 'arrow') {{
                    const angle = getArrowTangentAngle(arrow, false);
                    const decor = getArrowDecorPoints(x2, y2, angle, arrowSize);
                    head = arrowGroup.polygon([[decor.tip.x, decor.tip.y],[decor.left.x, decor.left.y],[decor.right.x, decor.right.y]]).fill(arrowColor).stroke({{ color: arrowColor, width: 0 }}).attr({{ 'data-id': `${{arrowId}}_head`, 'data-type': 'arrow-head' }});
                }} else if (baseType === 'inhibition') {{
                    const angle = getArrowTangentAngle(arrow, false);
                    const barAngle = getArrowInhibitorBarAngle(arrow, angle);
                    const bar = getArrowInhibitorBar(x2, y2, barAngle, arrowSize);
                    head = arrowGroup.line(bar.left.x, bar.left.y, bar.right.x, bar.right.y).stroke({{ color: arrowColor, width: 1 }}).attr({{ 'data-id': `${{arrowId}}_head`, 'data-type': 'arrow-head' }});
                }} else if (SHAPED_ARROW_HEAD_TYPES.has(baseType)) {{
                    head = drawShapedArrowHead(arrowId, baseType, x2, y2, getArrowTangentAngle(arrow, false), arrowColor);
                }}
                updateArrowHeadHitbox(arrowId, x2, y2);
                refreshArrowGeometry(arrowId);
                return head;
            }};
            const updateArrowHeadHitbox = (arrowId, x, y) => {{
                const headHitbox = arrowHandleGroups[arrowId]?.headHitbox;
                if (headHitbox) {{
                    headHitbox.cx(x).cy(y);
                }}
            }};
            const rebuildAttachmentsIndex = () => {{
                attachments = {{}};
                arrows.forEach((arrow, index) => {{
                    if (!arrow) return;
                    const arrowId = arrowIdFromIndex(index);
                    if (!arrowId) return;
                    const pushAtt = (pid, side, type) => {{
                        if (!pid || !side || !protboxMap[pid]) return;
                        attachments[pid] = attachments[pid] || {{}};
                        attachments[pid][side] = attachments[pid][side] || [];
                        attachments[pid][side].push({{ type, arrow, arrowId, side }});
                    }};
                    pushAtt(arrow.protbox_id_1, arrow.protbox_id_1_side, 'start');
                    pushAtt(arrow.protbox_id_2, arrow.protbox_id_2_side, 'end');
                }});
            }};
            const reattachArrowPayloads = (payloads) => {{
                if (!Array.isArray(payloads) || !payloads.length) return;
                payloads.forEach(payload => {{
                    if (!payload || !payload.arrow_id || !payload.protbox_id) return;
                    const arrow = getArrowById(payload.arrow_id);
                    if (!arrow) return;
                    const num = payload.end === 'start' ? '1' : '2';
                    const coordKeyX = payload.end === 'start' ? 'x1' : 'x2';
                    const coordKeyY = payload.end === 'start' ? 'y1' : 'y2';
                    arrow[`protbox_id_${{num}}`] = payload.protbox_id;
                    if (payload.side) {{
                        arrow[`protbox_id_${{num}}_side`] = payload.side;
                    }}
                    arrow[coordKeyX] = payload.x;
                    arrow[coordKeyY] = payload.y;
                    const arrowElement = draw.find(`[data-id="${{payload.arrow_id}}"]`)[0];
                    const arrowHitbox = draw.find(`[data-id="${{payload.arrow_id}}_hit"]`)[0];
                    if (arrowElement) {{
                        if (payload.end === 'start') {{
                            arrowElement.attr({{ x1: payload.x, y1: payload.y }});
                        }} else {{
                            arrowElement.attr({{ x2: payload.x, y2: payload.y }});
                        }}
                    }}
                    ensureArrowHandle(payload.arrow_id, payload.end);
                    const handleKey = payload.end === 'start' ? 'startHandle' : 'endHandle';
                    const handle = arrowHandleGroups[payload.arrow_id]?.[handleKey];
                    if (handle) handle.cx(payload.x).cy(payload.y);
                    refreshArrowGeometry(payload.arrow_id);
                    attachments[payload.protbox_id] = attachments[payload.protbox_id] || {{}};
                    if (payload.side) {{
                        attachments[payload.protbox_id][payload.side] = attachments[payload.protbox_id][payload.side] || [];
                        attachments[payload.protbox_id][payload.side].push({{
                            type: payload.end === 'end' ? 'end' : 'start',
                            arrow,
                            arrowId: payload.arrow_id,
                            side: payload.side
                        }});
                        updateArrowPositions(payload.protbox_id, payload.side);
                    }}
                }});
            }};
            const deleteArrowById = (arrowId, options = {{}}) => {{
                if (!arrowId) return false;
                const idx = parseArrowIndex(arrowId);
                if (idx === null || idx < 0 || idx >= arrows.length) return false;
                const arrow = arrows[idx];
                if (!arrow) return false;
                const snapshot = cloneData(arrow);
                detachDependentArrows(arrowId);
                cleanupProtboxAttachmentsForArrow(arrowId);
                pruneAttachedByReferences(arrowId);
                removeElementByDataId(`${{arrowId}}_head`);
                removeElementByDataId(`${{arrowId}}_hit`);
                removeElementByDataId(`${{arrowId}}`);
                removeElementByDataId(`${{arrowId}}_start`);
                removeElementByDataId(`${{arrowId}}_end`);
                if (arrowHandleGroups[arrowId]) {{
                    Object.values(arrowHandleGroups[arrowId]).forEach(handle => {{
                        try {{ handle?.remove(); }} catch (err) {{}}
                    }});
                    delete arrowHandleGroups[arrowId];
                }}
                delete attachedBy[arrowId];
                arrows[idx] = null;
                if (!options.silent) {{
                    Shiny?.setInputValue('delete_element', {{ type: 'arrow', id: arrowId, arrow_index: idx, timestamp: Date.now() }}, {{ priority: 'event' }});
                }}
                if (mkHistory && options.suppressHistory !== true && snapshot) {{
                    const entry = {{
                        kind: 'arrow-delete',
                        arrowId,
                        index: idx,
                        snapshot
                    }};
                    entry.handlers = {{
                        undo: () => mkHistory.runWithoutRecording(() => {{
                            restoreArrowSnapshot(entry.snapshot, entry.index);
                        }}),
                        redo: () => mkHistory.runWithoutRecording(() => {{
                            deleteArrowById(entry.arrowId, {{ silent: true, suppressHistory: true }});
                            rebuildAttachmentsIndex();
                        }})
                    }};
                    mkHistory.recordAction(entry);
                }}
                return true;
            }};
            const deleteCompoundById = (compoundId, options = {{}}) => {{
                if (!compoundId) return false;
                removeElementByDataId(compoundId);
                removeElementByDataId(`${{compoundId}}_label`);
                let payloadId = null;
                const idx = compounds.findIndex(c => c && (c._client_id === compoundId || `compound_${{c.compound_id}}` === compoundId));
                const snapshot = idx >= 0 ? cloneData(compounds[idx]) : null;
                if (snapshot && !snapshot._client_id) {{
                    snapshot._client_id = compoundId;
                }}
                if (idx >= 0) {{
                    payloadId = compounds[idx]?.compound_id ?? null;
                    compounds.splice(idx, 1);
                }}
                Shiny?.setInputValue('delete_element', {{ type: 'compound', id: compoundId, compound_id: payloadId, timestamp: Date.now() }}, {{ priority: 'event' }});
                if (mkHistory && options.suppressHistory !== true && snapshot) {{
                    const entry = {{
                        kind: 'compound-delete',
                        snapshot,
                        index: idx
                    }};
                    entry.handlers = {{
                        undo: () => mkHistory.runWithoutRecording(() => {{
                            restoreCompoundSnapshot(snapshot, entry.index);
                        }}),
                        redo: () => mkHistory.runWithoutRecording(() => {{
                            deleteCompoundById(snapshot._client_id || compoundId, {{ suppressHistory: true }});
                        }})
                    }};
                    mkHistory.recordAction(entry);
                }}
                return true;
            }};
            const deleteFigureKeyById = (keyId) => {{
                if (!keyId) return false;
                removeElementByDataId(keyId);
                if (elementGroups[keyId]) {{
                    delete elementGroups[keyId];
                }}
                return true;
            }};
            const deleteTextBoxById = (textId, options = {{}}) => {{
                if (!textId) return false;
                removeElementByDataId(textId);
                removeElementByDataId(`${{textId}}_label`);
                removeTextHandles(textId);
                if (activeTextEditorId === textId) {{
                    exitTextEditMode(false);
                }}
                let payloadId = null;
                const idx = textBlocks.findIndex(tb => tb && (tb._client_id === textId || `text_${{tb.text_id}}` === textId));
                const snapshot = idx >= 0 ? cloneData(textBlocks[idx]) : null;
                if (snapshot && !snapshot._client_id) {{
                    snapshot._client_id = textId;
                }}
                if (idx >= 0) {{
                    payloadId = textBlocks[idx]?.text_id ?? null;
                    textBlocks.splice(idx, 1);
                }}
                Shiny?.setInputValue('delete_element', {{ type: 'text-box', id: textId, text_id: payloadId, timestamp: Date.now() }}, {{ priority: 'event' }});
                if (mkHistory && options.suppressHistory !== true && snapshot) {{
                    const entry = {{
                        kind: 'text-delete',
                        snapshot,
                        index: idx
                    }};
                    entry.handlers = {{
                        undo: () => mkHistory.runWithoutRecording(() => {{
                            restoreTextSnapshot(snapshot, entry.index);
                        }}),
                        redo: () => mkHistory.runWithoutRecording(() => {{
                            deleteTextBoxById(snapshot._client_id || textId, {{ suppressHistory: true }});
                        }})
                    }};
                    mkHistory.recordAction(entry);
                }}
                return true;
            }};
            const deletePtmFromProtbox = (protboxId, meta, options = {{}}) => {{
                if (!protboxId || !meta) return false;
                const targetId = normalizeProtboxId(protboxId);
                if (!targetId) return false;
                const entries = elementGroups[targetId];
                if (!entries) return false;
                const snapshot = capturePtmSnapshot(targetId, meta);
                const shapeId = ptmElementId(targetId, meta.uniprot, meta.ptmKey, 'shape');
                const labelId = ptmElementId(targetId, meta.uniprot, meta.ptmKey, 'label');
                const symbolId = ptmElementId(targetId, meta.uniprot, meta.ptmKey, 'symbol');
                clearPtmSegmentEntries(targetId, shapeId);
                [shapeId, labelId, symbolId].forEach(id => removeElementByDataId(id));
                elementGroups[targetId] = entries.filter(entry => {{
                    if (!entry?.element?.attr) return true;
                    const entryId = entry.element.attr('data-id');
                    const entryShapeId = entry.element.attr('data-ptm-shape-id');
                    return entryId !== shapeId && entryId !== labelId && entryId !== symbolId && entryShapeId !== shapeId;
                }});
                recordPtmOverride(targetId, meta.uniprot, meta.ptmKey, {{ hidden: true }});
                updateHandleDists(targetId);
                if (attachments[targetId]) {{
                    Object.keys(attachments[targetId]).forEach(side => updateArrowPositions(targetId, side));
                }}
                Shiny?.setInputValue('delete_element', {{
                    type: 'ptm',
                    protbox_id: targetId,
                    uniprot: meta.uniprot,
                    ptm_key: meta.ptmKey,
                    timestamp: Date.now()
                }}, {{ priority: 'event' }});
                if (mkHistory && options.suppressHistory !== true && snapshot) {{
                    const entry = {{
                        kind: 'ptm-delete',
                        snapshot
                    }};
                    entry.handlers = {{
                        undo: () => mkHistory.runWithoutRecording(() => {{
                            spawnPtmForProtbox(targetId, meta.uniprot, meta.ptmKey, {{
                                recordHistory: false,
                                snapshot
                            }});
                        }}),
                        redo: () => mkHistory.runWithoutRecording(() => {{
                            deletePtmFromProtbox(targetId, meta, {{ suppressHistory: true }});
                        }})
                    }};
                    mkHistory.recordAction(entry);
                }}
                return true;
            }};
            const deleteProtboxById = (protboxId, options = {{}}) => {{
                const targetId = normalizeProtboxId(protboxId);
                if (!targetId) return false;
                const idx = protBoxes.findIndex(pb => normalizeProtboxId(pb?.protbox_id) === targetId);
                if (idx === -1) return false;
                const snapshot = cloneData(protBoxes[idx]);
                const detachedArrowPayloads = detachArrowsFromProtbox(targetId);
                (elementGroups[targetId] || []).forEach(entry => {{
                    try {{ entry.element?.remove(); }} catch (err) {{}}
                }});
                delete elementGroups[targetId];
                removeElementByDataId(targetId);
                removeElementByDataId(`${{targetId}}_label`);
                delete protboxMap[targetId];
                delete protboxSnapPoints[targetId];
                delete protboxHandleDists[targetId];
                delete currentSelected[targetId];
                protBoxes.splice(idx, 1);
                if (Array.isArray(groups)) {{
                    groups.forEach(group => {{
                        if (Array.isArray(group?.protbox_ids)) {{
                            group.protbox_ids = group.protbox_ids.filter(id => normalizeProtboxId(id) !== targetId);
                        }}
                        if (Array.isArray(group?.members)) {{
                            group.members = group.members.filter(m => !(m && m.type === 'prot-box' && normalizeProtboxId(m.id) === targetId));
                        }}
                    }});
                }}
                if (Object.keys(groupMap).length) {{
                    const toRemove = [];
                    Object.keys(groupMap).forEach(gid => {{
                        const g = groupMap[gid];
                        if (!g) return;
                        if (Array.isArray(g.members)) {{
                            g.members = g.members.filter(m => !(m && m.type === 'prot-box' && normalizeProtboxId(m.id) === targetId));
                        }}
                        g.protbox_ids = (g.protbox_ids || []).filter(pid => normalizeProtboxId(pid) !== targetId);
                        if (!g.members || !g.members.length) {{
                            toRemove.push(gid);
                        }}
                    }});
                    toRemove.forEach(gid => ungroupGroup(gid));
                    rebuildGroupIndexes();
                    Object.keys(groupMap).forEach(gid => refreshGroupVisual(gid));
                    if (Array.isArray(groups)) {{
                        groups.length = 0;
                        Object.values(groupMap).forEach(g => groups.push(g));
                    }}
                    updateGroupSelectionDisplay();
                    syncGroupsToServer();
                }}
                Shiny?.setInputValue('delete_element', {{
                    type: 'prot-box',
                    id: targetId,
                    protbox_id: targetId,
                    detached_arrows: detachedArrowPayloads,
                    timestamp: Date.now()
                }}, {{ priority: 'event' }});
                if (mkHistory && options.suppressHistory !== true && snapshot) {{
                    const entry = {{
                        kind: 'protbox-delete',
                        protbox: snapshot,
                        index: idx,
                        detached_arrows: cloneData(detachedArrowPayloads)
                    }};
                    entry.handlers = {{
                        undo: () => mkHistory.runWithoutRecording(() => {{
                            if (restoreProtboxSnapshot(entry.protbox, entry.index)) {{
                                reattachArrowPayloads(entry.detached_arrows);
                            }}
                        }}),
                        redo: () => mkHistory.runWithoutRecording(() => {{
                            deleteProtboxById(entry.protbox.protbox_id, {{ suppressHistory: true }});
                        }})
                    }};
                    mkHistory.recordAction(entry);
                }}
                return true;
            }};
            const isEditableTarget = (target) => {{
                if (!target) return false;
                const tag = target.tagName ? target.tagName.toLowerCase() : '';
                if (['input', 'textarea', 'select'].includes(tag)) return true;
                return Boolean(target.isContentEditable);
            }};
            const deleteSelectedElement = () => {{
                const resolvedArrowId = resolveSelectedArrowActionId();
                if (!resolvedArrowId) {{
                    if (!selectedType) return;
                    const hasSelectedId = !(selectedId === null || selectedId === undefined || String(selectedId).trim() === '');
                    if (!hasSelectedId) return;
                }}
                const selectedEntries = Array.from(selectionMap.values()).filter(Boolean);
                if (selectedEntries.length > 1) {{
                    const deletions = [];
                    const seenKeys = new Set();
                    selectedEntries.forEach(entry => {{
                        if (!entry) return;
                        const entryKeyValue = selectionKey(entry.type, entry.id);
                        if (!entryKeyValue || seenKeys.has(entryKeyValue)) return;
                        seenKeys.add(entryKeyValue);
                        if (entry.type === 'arrow') {{
                            const idx = parseArrowIndex(entry.id);
                            if (idx === null || idx < 0 || idx >= arrows.length || !arrows[idx]) return;
                            deletions.push({{
                                kind: 'arrow',
                                id: entry.id,
                                index: idx,
                                snapshot: cloneData(arrows[idx])
                            }});
                            return;
                        }}
                        if (entry.type === 'compound') {{
                            const idx = compounds.findIndex(c => c && (c._client_id === entry.id || `compound_${{c.compound_id}}` === entry.id));
                            if (idx < 0 || !compounds[idx]) return;
                            deletions.push({{
                                kind: 'compound',
                                id: entry.id,
                                index: idx,
                                snapshot: cloneData(compounds[idx])
                            }});
                            return;
                        }}
                        if (entry.type === 'text-box') {{
                            const idx = textBlocks.findIndex(tb => tb && (tb._client_id === entry.id || `text_${{tb.text_id}}` === entry.id));
                            if (idx < 0 || !textBlocks[idx]) return;
                            deletions.push({{
                                kind: 'text-box',
                                id: entry.id,
                                index: idx,
                                snapshot: cloneData(textBlocks[idx])
                            }});
                            return;
                        }}
                        if (entry.type === 'prot-box') {{
                            const pid = normalizeProtboxId(entry.id);
                            const idx = protBoxes.findIndex(pb => normalizeProtboxId(pb?.protbox_id) === pid);
                            if (!pid || idx < 0 || !protBoxes[idx]) return;
                            deletions.push({{
                                kind: 'prot-box',
                                id: pid,
                                index: idx,
                                snapshot: cloneData(protBoxes[idx]),
                                detached_arrows: cloneData(captureAttachedArrowSnapshots(pid))
                            }});
                            return;
                        }}
                        if (entry.type === 'ptm-shape' || entry.type === 'ptm-label' || entry.type === 'ptm-symbol') {{
                            const meta = parsePtmElementId(entry.id);
                            const protboxId = entry.protboxId || null;
                            const snapshot = meta && protboxId ? capturePtmSnapshot(protboxId, meta) : null;
                            if (!meta || !protboxId || !snapshot) return;
                            deletions.push({{
                                kind: 'ptm',
                                id: entry.id,
                                protboxId,
                                meta,
                                snapshot
                            }});
                        }}
                    }});
                    if (deletions.length) {{
                        deselectElement();
                        deletions.slice().reverse().forEach(item => {{
                            if (item.kind === 'arrow') deleteArrowById(item.id, {{ suppressHistory: true }});
                            else if (item.kind === 'compound') deleteCompoundById(item.id, {{ suppressHistory: true }});
                            else if (item.kind === 'text-box') deleteTextBoxById(item.id, {{ suppressHistory: true }});
                            else if (item.kind === 'prot-box') deleteProtboxById(item.id, {{ suppressHistory: true }});
                            else if (item.kind === 'ptm') deletePtmFromProtbox(item.protboxId, item.meta, {{ suppressHistory: true }});
                        }});
                        if (mkHistory) {{
                            const entry = {{
                                kind: 'multi-delete',
                                deletions: cloneData(deletions)
                            }};
                            entry.handlers = {{
                                undo: () => mkHistory.runWithoutRecording(() => {{
                                    (entry.deletions || []).forEach(item => {{
                                        if (item.kind === 'prot-box') {{
                                            if (restoreProtboxSnapshot(item.snapshot, item.index)) {{
                                                reattachArrowPayloads(item.detached_arrows);
                                            }}
                                        }}
                                    }});
                                    (entry.deletions || []).forEach(item => {{
                                        if (item.kind === 'compound') restoreCompoundSnapshot(item.snapshot, item.index);
                                        else if (item.kind === 'text-box') restoreTextSnapshot(item.snapshot, item.index);
                                    }});
                                    (entry.deletions || []).forEach(item => {{
                                        if (item.kind === 'arrow') restoreArrowSnapshot(item.snapshot, item.index);
                                        else if (item.kind === 'ptm') {{
                                            spawnPtmForProtbox(item.protboxId, item.meta.uniprot, item.meta.ptmKey, {{
                                                recordHistory: false,
                                                snapshot: item.snapshot
                                            }});
                                        }}
                                    }});
                                }}),
                                redo: () => mkHistory.runWithoutRecording(() => {{
                                    (entry.deletions || []).slice().reverse().forEach(item => {{
                                        if (item.kind === 'arrow') deleteArrowById(item.id, {{ silent: true, suppressHistory: true }});
                                        else if (item.kind === 'compound') deleteCompoundById(item.id, {{ suppressHistory: true }});
                                        else if (item.kind === 'text-box') deleteTextBoxById(item.id, {{ suppressHistory: true }});
                                        else if (item.kind === 'prot-box') deleteProtboxById(item.id, {{ suppressHistory: true }});
                                        else if (item.kind === 'ptm') deletePtmFromProtbox(item.protboxId, item.meta, {{ suppressHistory: true }});
                                    }});
                                }})
                            }};
                            mkHistory.recordAction(entry);
                        }}
                        return;
                    }}
                }}
                const targetId = selectedId;
                const targetType = selectedType;
                const targetProtboxId = selectedProtboxId;
                if (targetType === 'prot-box') {{
                    const deletedProt = deleteProtboxById(targetId);
                    if (deletedProt) {{
                        deselectElement();
                    }}
                    return;
                }} else if (targetType === 'group') {{
                    ungroupGroup(targetId);
                    return;
                }}
                deselectElement();
                let deleted = false;
                if (targetType === 'arrow' || targetType === 'arrow-hitbox' || targetType === 'arrow-head' || targetType === 'arrow-start' || targetType === 'arrow-end' || targetType === 'arrow-mid' || resolvedArrowId) {{
                    const arrowId = resolvedArrowId || (targetType === 'arrow' ? targetId : targetId.replace(/_(start|end|mid)$/, ''));
                    deleted = deleteArrowById(arrowId);
                }} else if (targetType === 'compound') {{
                    deleted = deleteCompoundById(targetId);
                }} else if (targetType === 'figure-key') {{
                    deleted = deleteFigureKeyById(targetId);
                }} else if (targetType === 'text-box') {{
                    deleted = deleteTextBoxById(targetId);
                }} else if (targetType === 'ptm-shape' || targetType === 'ptm-label' || targetType === 'ptm-symbol') {{
                    const meta = parsePtmElementId(targetId);
                    if (meta && targetProtboxId) {{
                        deleted = deletePtmFromProtbox(targetProtboxId, meta);
                    }}
                }}
            }};
            const applyToArrowId = (arrowId, action) => {{
                if (!arrowId || typeof action !== 'function') return null;
                const arrow = getArrowById(arrowId);
                if (!arrow) return null;
                const result = action(arrowId, arrow);
                emitSelectionState();
                return result === undefined ? arrowId : result;
            }};
            const toggleDashForArrowId = (arrowId) => applyToArrowId(arrowId, () => setArrowDashState(arrowId, !getArrowById(arrowId)?.dashed));
            const flipArrowId = (arrowId) => applyToArrowId(arrowId, (aid, ar) => {{
                const swapFields = (obj, a, b) => {{ const tmp = obj[a]; obj[a] = obj[b]; obj[b] = tmp; }};
                swapFields(ar, 'x1', 'x2'); swapFields(ar, 'y1', 'y2');
                swapFields(ar, 'protbox_id_1', 'protbox_id_2');
                swapFields(ar, 'protbox_id_1_side', 'protbox_id_2_side');
                swapFields(ar, 'attached_arrow_1', 'attached_arrow_2');
                swapFields(ar, 'attached_end_1', 'attached_end_2');
                if (isArrowBent(ar)) {{
                    const midpoint = getArrowMidpoint(ar);
                    setArrowBentState(ar, true, midpoint);
                }}
                updateArrowVisual(aid);
                rebuildAttachmentsIndex();
                updateAttachedArrows(aid, 'start');
                updateAttachedArrows(aid, 'end');
            }});
            const cycleTypeForArrowId = (arrowId) => applyToArrowId(arrowId, (aid, ar) => {{
                const order = ['arrow', 'inhibition', 'circle', 'binding', 'cleavage', 'line'];
                const dashedPrefix = String(ar.line || '').startsWith('dashed_') ? 'dashed_' : '';
                const idx = order.indexOf(getArrowBaseType(ar));
                const next = order[(idx + 1) % order.length];
                ar.line = dashedPrefix + next;
                updateArrowVisual(aid);
                translateArrowByDelta(aid, 0, 0);
                rebuildAttachmentsIndex();
                updateAttachedArrows(aid, 'start');
                updateAttachedArrows(aid, 'end');
            }});
            const createInteractionBetweenConnectNodes = (fromNode, toNode, type = 'arrow', options = {{}}) => {{
                if (!fromNode || !toNode) return null;
                if (fromNode.kind === 'prot-box' && toNode.kind === 'prot-box') {{
                    return createInteractionBetweenProtboxes(fromNode.id, toNode.id, type, options);
                }}
                const useShortest = options.side_mode === 'shortest_free';
                let p1 = null;
                let p2 = null;
                if (useShortest) {{
                    const points = shortestRectPoints(fromNode, toNode, Number.isFinite(Number(options.buffer)) ? Number(options.buffer) : 3);
                    p1 = points?.p1 || null;
                    p2 = points?.p2 || null;
                }} else {{
                    const theta = Math.atan2((toNode.cy || 0) - (fromNode.cy || 0), (toNode.cx || 0) - (fromNode.cx || 0)) * 180 / Math.PI;
                    const sideA = pickSideFromTheta(theta);
                    const sideB = oppositeSide(sideA);
                    const buffer = Number.isFinite(Number(options.buffer)) ? Number(options.buffer) : 5;
                    p1 = rectAnchorPoint(fromNode, sideA, buffer);
                    p2 = rectAnchorPoint(toNode, sideB, buffer);
                }}
                if (!p1 || !p2) return null;
                const newArrow = {{ line: type, dashed: options.dashed === true, x1: p1.x, y1: p1.y, x2: p2.x, y2: p2.y }};
                arrows.push(newArrow);
                drawArrows([newArrow], {{ force: true }});
                rebuildAttachmentsIndex();
                const arrowId = arrowIdFromIndex(arrows.length - 1);
                updateAttachedArrows(arrowId, 'start');
                updateAttachedArrows(arrowId, 'end');
                Shiny?.setInputValue('add_arrow', {{ line: type, x1: p1.x, y1: p1.y, x2: p2.x, y2: p2.y }}, {{ priority: 'event' }});
                return arrowId;
            }};
            const orderConnectNodes = (first, second) => {{
                if (!first || !second) return {{ from: first, to: second }};
                let from = first;
                let to = second;
                const dx = (second.cx || 0) - (first.cx || 0);
                const dy = (second.cy || 0) - (first.cy || 0);
                if (Math.abs(dx) > 5) {{
                    if (dx < 0) {{
                        from = second;
                        to = first;
                    }}
                }} else if (dy < 0) {{
                    from = second;
                    to = first;
                }}
                return {{ from, to }};
            }};
            const autoConnectSelectedProtboxesWith = (createArrowFn, resultKey = 'auto_connect_result') => {{
                const nodes = buildSelectionConnectNodes();
                if (!Array.isArray(nodes) || nodes.length < 2) return 0;
                let created = 0;
                const createdEntries = [];
                const deg = {{}};
                const connSet = new Set();
                const addConnKey = (a, b) => connSet.add(a < b ? `${{a}}|${{b}}` : `${{b}}|${{a}}`);
                const hasConn = (a, b) => connSet.has(a < b ? `${{a}}|${{b}}` : `${{b}}|${{a}}`) || !!findArrowBetweenProtboxes(a, b);
                const memberToNode = {{}};
                nodes.forEach(node => {{
                    (node.members || []).forEach(memberId => {{
                        if (memberId !== undefined && memberId !== null) {{
                            memberToNode[String(memberId)] = node.key;
                        }}
                    }});
                }});
                (arrows || []).forEach(ar => {{
                    if (!ar) return;
                    const a = ar.protbox_id_1, b = ar.protbox_id_2;
                    const keyA = a !== undefined && a !== null ? memberToNode[String(a)] : null;
                    const keyB = b !== undefined && b !== null ? memberToNode[String(b)] : null;
                    if (keyA) deg[keyA] = (deg[keyA] || 0) + 1;
                    if (keyB) deg[keyB] = (deg[keyB] || 0) + 1;
                    if (keyA && keyB && keyA !== keyB) addConnKey(keyA, keyB);
                }});
                const recordConn = (fromId, toId) => {{
                    addConnKey(fromId, toId);
                    deg[fromId] = (deg[fromId] || 0) + 1;
                    deg[toId] = (deg[toId] || 0) + 1;
                }};
                const canAttach = (node) => (deg[node.key] || 0) < 2;
                const tryConnect = (from, to) => {{
                    if (!from || !to) return false;
                    if (to.cx <= from.cx - 5) return false;
                    if (!canAttach(from) || !canAttach(to)) return false;
                    if (hasConn(from.key, to.key)) return false;
                    const newId = typeof createArrowFn === 'function'
                        ? createArrowFn(from, to)
                        : createInteractionBetweenConnectNodes(from, to, 'arrow');
                    if (newId) {{
                        const idx = parseArrowIndex(newId);
                        const snap = idx !== null ? cloneData(arrows[idx]) : null;
                        if (snap) createdEntries.push({{ id: newId, idx, snapshot: snap }});
                    }}
                    recordConn(from.key, to.key);
                    created += 1;
                    return true;
                }};
                if (nodes.length === 2) {{
                    const ordered = orderConnectNodes(nodes[0], nodes[1]);
                    tryConnect(ordered.from, ordered.to);
                }} else {{
                const rowThreshold = 30;
                const rows = [];
                [...nodes].sort((a, b) => a.cy - b.cy).forEach(n => {{
                    const row = rows.find(r => Math.abs(r.centerY - n.cy) <= rowThreshold);
                    if (row) {{
                        row.nodes.push(n);
                        row.centerY = row.nodes.reduce((s, v) => s + v.cy, 0) / row.nodes.length;
                    }} else {{
                        rows.push({{ nodes: [n], centerY: n.cy }});
                    }}
                }});
                rows.forEach(r => r.nodes.sort((a, b) => a.cx - b.cx || a.cy - b.cy));
                rows.forEach(r => {{
                    const chain = r.nodes;
                    for (let i = 0; i < chain.length - 1; i++) {{
                        tryConnect(chain[i], chain[i + 1]);
                    }}
                    chain.forEach((n, idx) => {{
                        if ((deg[n.id] || 0) === 0) {{
                            const right = idx < chain.length - 1 ? chain[idx + 1] : null;
                            const left = idx > 0 ? chain[idx - 1] : null;
                            if (right && tryConnect(n, right)) return;
                            if (left) tryConnect(left, n);
                        }}
                    }});
                    chain.forEach((n, idx) => {{
                        if (!canAttach(n)) return;
                        const right = idx < chain.length - 1 ? chain[idx + 1] : null;
                        const left = idx > 0 ? chain[idx - 1] : null;
                        if (right && tryConnect(n, right)) return;
                        if (left) tryConnect(left, n);
                    }});
                }});
                }}
                try {{
                    Shiny?.setInputValue(resultKey, {{ count: created, protboxes: nodes.flatMap(node => node.members || []) }}, {{ priority: 'event' }});
                    if (mkHistory && createdEntries.length) {{
                        const entry = {{
                            kind: 'auto-connect',
                            arrows: cloneData(createdEntries)
                        }};
                        entry.handlers = {{
                            undo: () => mkHistory.runWithoutRecording(() => {{
                                createdEntries.slice().reverse().forEach(e => deleteArrowById(e.id, {{ silent: true }}));
                                rebuildAttachmentsIndex();
                            }}),
                            redo: () => mkHistory.runWithoutRecording(() => {{
                                createdEntries.forEach(e => {{
                                    if (typeof e.idx === 'number' && e.idx >= arrows.length) {{
                                        while (arrows.length <= e.idx) arrows.push(null);
                                    }}
                                    const clone = cloneData(e.snapshot);
                                    arrows[e.idx] = clone;
                                    drawArrows([clone], {{ force: true }});
                                    rebuildAttachmentsIndex();
                                    if (clone.protbox_id_1 && clone.protbox_id_1_side) updateArrowPositions(clone.protbox_id_1, clone.protbox_id_1_side);
                                    if (clone.protbox_id_2 && clone.protbox_id_2_side) updateArrowPositions(clone.protbox_id_2, clone.protbox_id_2_side);
                                    const aid = arrowIdFromIndex(e.idx);
                                    updateAttachedArrows(aid, 'start');
                                    updateAttachedArrows(aid, 'end');
                                }});
                            }})
                        }};
                        mkHistory.recordAction(entry);
                    }}
                }} catch (err) {{}}
                return created;
            }};
            autoConnectSelectedProtboxes = () => autoConnectSelectedProtboxesWith(
                (fromNode, toNode) => createInteractionBetweenConnectNodes(fromNode, toNode, 'arrow'),
                'auto_connect_result'
            );
            autoConnectSelectedProtboxesShortest = () => {{
                const nodes = buildSelectionConnectNodes();
                if (!Array.isArray(nodes) || nodes.length < 2) return 0;
                let created = 0;
                const createdEntries = [];
                const deg = {{}};
                const connSet = new Set();
                const addConnKey = (a, b) => connSet.add(a < b ? `${{a}}|${{b}}` : `${{b}}|${{a}}`);
                const hasConn = (a, b) => connSet.has(a < b ? `${{a}}|${{b}}` : `${{b}}|${{a}}`) || !!findArrowBetweenProtboxes(a, b);
                const memberToNode = {{}};
                nodes.forEach(node => {{
                    (node.members || []).forEach(memberId => {{
                        if (memberId !== undefined && memberId !== null) {{
                            memberToNode[String(memberId)] = node.key;
                        }}
                    }});
                }});
                (arrows || []).forEach(ar => {{
                    if (!ar) return;
                    const a = ar.protbox_id_1, b = ar.protbox_id_2;
                    const keyA = a !== undefined && a !== null ? memberToNode[String(a)] : null;
                    const keyB = b !== undefined && b !== null ? memberToNode[String(b)] : null;
                    if (keyA) deg[keyA] = (deg[keyA] || 0) + 1;
                    if (keyB) deg[keyB] = (deg[keyB] || 0) + 1;
                    if (keyA && keyB && keyA !== keyB) addConnKey(keyA, keyB);
                }});
                if (nodes.length === 2) {{
                    const ordered = orderConnectNodes(nodes[0], nodes[1]);
                    if ((deg[ordered.from.key] || 0) < 2 && (deg[ordered.to.key] || 0) < 2 && !hasConn(ordered.from.key, ordered.to.key)) {{
                        const newId = createInteractionBetweenConnectNodes(ordered.from, ordered.to, 'arrow', {{ side_mode: 'shortest_free', buffer: 3 }});
                        if (newId) {{
                            const idx = parseArrowIndex(newId);
                            const snap = idx !== null ? cloneData(arrows[idx]) : null;
                            if (snap) createdEntries.push({{ id: newId, idx, snapshot: snap }});
                            addConnKey(ordered.from.key, ordered.to.key);
                            deg[ordered.from.key] = (deg[ordered.from.key] || 0) + 1;
                            deg[ordered.to.key] = (deg[ordered.to.key] || 0) + 1;
                            created += 1;
                        }}
                    }}
                }} else {{
                const candidates = [];
                for (let i = 0; i < nodes.length - 1; i += 1) {{
                    for (let j = i + 1; j < nodes.length; j += 1) {{
                        const first = nodes[i];
                        const second = nodes[j];
                        let from = first;
                        let to = second;
                        const dx = second.cx - first.cx;
                        const dy = second.cy - first.cy;
                        if (Math.abs(dx) > 5) {{
                            if (dx < 0) {{ from = second; to = first; }}
                        }} else if (dy < 0) {{
                            from = second;
                            to = first;
                        }}
                        const points = shortestRectPoints(from, to, 3);
                        if (!points) continue;
                        const p1 = points.p1;
                        const p2 = points.p2;
                        candidates.push({{
                            fromNode: from,
                            toNode: to,
                            dist: Math.hypot((p2.x || 0) - (p1.x || 0), (p2.y || 0) - (p1.y || 0)),
                            fromCx: from.cx,
                            fromCy: from.cy,
                            toCx: to.cx,
                            toCy: to.cy,
                        }});
                    }}
                }}
                candidates.sort((a, b) => {{
                    if (Math.abs(a.dist - b.dist) > 0.01) return a.dist - b.dist;
                    if (Math.abs(a.fromCx - b.fromCx) > 0.01) return a.fromCx - b.fromCx;
                    if (Math.abs(a.fromCy - b.fromCy) > 0.01) return a.fromCy - b.fromCy;
                    return a.toCy - b.toCy;
                }});
                candidates.forEach(candidate => {{
                    if ((deg[candidate.fromNode.key] || 0) >= 2 || (deg[candidate.toNode.key] || 0) >= 2) return;
                    if (hasConn(candidate.fromNode.key, candidate.toNode.key)) return;
                    const newId = createInteractionBetweenConnectNodes(candidate.fromNode, candidate.toNode, 'arrow', {{ side_mode: 'shortest_free', buffer: 3 }});
                    if (!newId) return;
                    const idx = parseArrowIndex(newId);
                    const snap = idx !== null ? cloneData(arrows[idx]) : null;
                    if (snap) createdEntries.push({{ id: newId, idx, snapshot: snap }});
                    addConnKey(candidate.fromNode.key, candidate.toNode.key);
                    deg[candidate.fromNode.key] = (deg[candidate.fromNode.key] || 0) + 1;
                    deg[candidate.toNode.key] = (deg[candidate.toNode.key] || 0) + 1;
                    created += 1;
                }});
                }}
                try {{
                    Shiny?.setInputValue('auto_connect_shortest_result', {{ count: created, protboxes: nodes.flatMap(node => node.members || []) }}, {{ priority: 'event' }});
                    if (mkHistory && createdEntries.length) {{
                        const entry = {{
                            kind: 'auto-connect',
                            arrows: cloneData(createdEntries)
                        }};
                        entry.handlers = {{
                            undo: () => mkHistory.runWithoutRecording(() => {{
                                createdEntries.slice().reverse().forEach(e => deleteArrowById(e.id, {{ silent: true }}));
                                rebuildAttachmentsIndex();
                            }}),
                            redo: () => mkHistory.runWithoutRecording(() => {{
                                createdEntries.forEach(e => {{
                                    if (typeof e.idx === 'number' && e.idx >= arrows.length) {{
                                        while (arrows.length <= e.idx) arrows.push(null);
                                    }}
                                    const clone = cloneData(e.snapshot);
                                    arrows[e.idx] = clone;
                                    drawArrows([clone], {{ force: true }});
                                    rebuildAttachmentsIndex();
                                    if (clone.protbox_id_1 && clone.protbox_id_1_side) updateArrowPositions(clone.protbox_id_1, clone.protbox_id_1_side);
                                    if (clone.protbox_id_2 && clone.protbox_id_2_side) updateArrowPositions(clone.protbox_id_2, clone.protbox_id_2_side);
                                    const aid = arrowIdFromIndex(e.idx);
                                    updateAttachedArrows(aid, 'start');
                                    updateAttachedArrows(aid, 'end');
                                }});
                            }})
                        }};
                        mkHistory.recordAction(entry);
                    }}
                }} catch (err) {{}}
                return created;
            }};
            const tryHandleDeleteShortcut = (e) => {{
                if (!e) return false;
                if (e.__mkHistoryHandled) return true;
                if (!(e.key === 'Backspace' || e.key === 'Delete')) return false;
                const isShapeSelection = selectedType === 'text-box' && findTextBlockByDomId(selectedId)?.shape_type;
                if (!isShapeSelection && isEditableTarget(e.target)) return false;
                if (!canDeleteSelection()) return false;
                e.__mkHistoryHandled = true;
                e.preventDefault();
                if (typeof e.stopPropagation === 'function') e.stopPropagation();
                if (typeof e.stopImmediatePropagation === 'function') e.stopImmediatePropagation();
                deleteSelectedElement();
                return true;
            }};
            const tryHandleHistoryShortcut = (e) => {{
                if (!e) return false;
                if (e.__mkHistoryHandled) return true;
                const keyLower = typeof e.key === 'string' ? e.key.toLowerCase() : '';
                if (!(e.ctrlKey || e.metaKey)) return false;
                if (isEditableTarget(e.target)) return false;
                if (keyLower === 'z') {{
                    e.__mkHistoryHandled = true;
                    e.preventDefault();
                    if (typeof e.stopPropagation === 'function') e.stopPropagation();
                    if (typeof e.stopImmediatePropagation === 'function') e.stopImmediatePropagation();
                    if (e.shiftKey) {{
                        mkHistory?.redo();
                    }} else {{
                        mkHistory?.undo();
                    }}
                    return true;
                }}
                if (keyLower === 'y') {{
                    e.__mkHistoryHandled = true;
                    e.preventDefault();
                    if (typeof e.stopPropagation === 'function') e.stopPropagation();
                    if (typeof e.stopImmediatePropagation === 'function') e.stopImmediatePropagation();
                    mkHistory?.redo();
                    return true;
                }}
                return false;
            }};
            const tryHandleArrowClipboardShortcut = (e) => {{
                if (!e) return false;
                if (e.__mkHistoryHandled) return true;
                const keyLower = typeof e.key === 'string' ? e.key.toLowerCase() : '';
                if (!(e.ctrlKey || e.metaKey)) return false;
                if (isEditableTarget(e.target)) return false;
                if (keyLower === 'c') {{
                    const copied = copySelectedArrowsToClipboard();
                    if (!copied) return false;
                    e.__mkHistoryHandled = true;
                    e.preventDefault();
                    if (typeof e.stopPropagation === 'function') e.stopPropagation();
                    if (typeof e.stopImmediatePropagation === 'function') e.stopImmediatePropagation();
                    return true;
                }}
                if (keyLower === 'v') {{
                    const created = pasteArrowsFromClipboard();
                    if (!created.length) return false;
                    e.__mkHistoryHandled = true;
                    e.preventDefault();
                    if (typeof e.stopPropagation === 'function') e.stopPropagation();
                    if (typeof e.stopImmediatePropagation === 'function') e.stopImmediatePropagation();
                    return true;
                }}
                return false;
            }};
            if (container.__mkViewerKeyboardHandler) {{
                document.removeEventListener('keydown', container.__mkViewerKeyboardHandler);
            }}
            const viewerKeyboardHandler = (e) => {{
                if (e.key === 'Shift') {{
                    shiftKeyDown = true;
                }}
                const targetEditable = isEditableTarget(e.target);
                if (tryHandleDeleteShortcut(e)) {{
                    return;
                }}
                if (tryHandleHistoryShortcut(e)) {{
                    return;
                }}
                if (tryHandleArrowClipboardShortcut(e)) {{
                    return;
                }}
                if (isTextEditing && activeTextEditorId) {{
                    if (e.key === 'Escape') {{
                        e.preventDefault();
                        exitTextEditMode(true);
                        deselectElement();
                    }}
                    return;
                }}
                const keyLower = typeof e.key === 'string' ? e.key.toLowerCase() : '';
                const selectedProtIds = getSelectedProtboxes();
                const selectedArrowId = resolveSelectedArrowActionId();
                const autoConnectSelectedProtboxesWith = (createArrowFn, resultKey = 'auto_connect_result') => {{
                    const protIds = getSelectedProtboxes();
                    if (!Array.isArray(protIds) || protIds.length < 2) return 0;
                    let created = 0;
                    const createdEntries = [];
                    const nodes = protIds.map(id => {{
                        const pb = protboxMap[id];
                        if (!pb) return null;
                        const w = pb.width || 0, h = pb.height || 0;
                        return {{ id, x: pb.x || 0, y: pb.y || 0, h, w, cx: (pb.x || 0) + w / 2, cy: (pb.y || 0) + h / 2 }};
                    }}).filter(Boolean);
                    if (!nodes.length) return 0;
                    const deg = {{}};
                    const connSet = new Set();
                    const addConnKey = (a, b) => connSet.add(a < b ? `${{a}}|${{b}}` : `${{b}}|${{a}}`);
                    const hasConn = (a, b) => connSet.has(a < b ? `${{a}}|${{b}}` : `${{b}}|${{a}}`) || !!findArrowBetweenProtboxes(a, b);
                    (arrows || []).forEach(ar => {{
                        if (!ar) return;
                        const a = ar.protbox_id_1, b = ar.protbox_id_2;
                        if (a && protIds.includes(a)) deg[a] = (deg[a] || 0) + 1;
                        if (b && protIds.includes(b)) deg[b] = (deg[b] || 0) + 1;
                        if (protIds.includes(a) && protIds.includes(b)) addConnKey(a, b);
                    }});
                    const recordConn = (fromId, toId) => {{
                        addConnKey(fromId, toId);
                        deg[fromId] = (deg[fromId] || 0) + 1;
                        deg[toId] = (deg[toId] || 0) + 1;
                    }};
                    const canAttach = (node) => (deg[node.id] || 0) < 2;
                    const tryConnect = (from, to) => {{
                        if (!from || !to) return false;
                        if (to.cx <= from.cx - 5) return false;
                        if (!canAttach(from) || !canAttach(to)) return false;
                        if (hasConn(from.id, to.id)) return false;
                        const newId = typeof createArrowFn === 'function'
                            ? createArrowFn(from.id, to.id)
                            : createInteractionBetweenProtboxes(from.id, to.id, 'arrow');
                        if (newId) {{
                            const idx = parseArrowIndex(newId);
                            const snap = idx !== null ? cloneData(arrows[idx]) : null;
                            if (snap) createdEntries.push({{ id: newId, idx, snapshot: snap }});
                        }}
                        recordConn(from.id, to.id);
                        created += 1;
                        return true;
                    }};
                    // Cluster into rows by vertical proximity
                    const rowThreshold = 30;
                    const rows = [];
                    [...nodes].sort((a, b) => a.cy - b.cy).forEach(n => {{
                        const row = rows.find(r => Math.abs(r.centerY - n.cy) <= rowThreshold);
                        if (row) {{
                            row.nodes.push(n);
                            row.centerY = row.nodes.reduce((s, v) => s + v.cy, 0) / row.nodes.length;
                        }} else {{
                            rows.push({{ nodes: [n], centerY: n.cy }});
                        }}
                    }});
                    rows.forEach(r => r.nodes.sort((a, b) => a.cx - b.cx || a.cy - b.cy));
                    // Connect within each row only
                    rows.forEach(r => {{
                        const chain = r.nodes;
                        for (let i = 0; i < chain.length - 1; i++) {{
                            tryConnect(chain[i], chain[i + 1]);
                        }}
                        // Ensure each node has at least one connection in its row
                        chain.forEach((n, idx) => {{
                            if ((deg[n.id] || 0) === 0) {{
                                const right = idx < chain.length - 1 ? chain[idx + 1] : null;
                                const left = idx > 0 ? chain[idx - 1] : null;
                                if (right && tryConnect(n, right)) return;
                                if (left) tryConnect(left, n);
                            }}
                        }});
                        // Optional second connection in-row (still max degree 2)
                        chain.forEach((n, idx) => {{
                            if (!canAttach(n)) return;
                            const right = idx < chain.length - 1 ? chain[idx + 1] : null;
                            const left = idx > 0 ? chain[idx - 1] : null;
                            if (right && tryConnect(n, right)) return;
                            if (left) tryConnect(left, n);
                        }});
                    }});
                    try {{
                        console.log('mk: autoConnect created', created, 'arrows for', protIds);
                        Shiny?.setInputValue(resultKey, {{ count: created, protboxes: protIds }}, {{ priority: 'event' }});
                        if (mkHistory && createdEntries.length) {{
                            const entry = {{
                                kind: 'auto-connect',
                                arrows: cloneData(createdEntries)
                            }};
                            entry.handlers = {{
                                undo: () => mkHistory.runWithoutRecording(() => {{
                                    createdEntries.slice().reverse().forEach(e => deleteArrowById(e.id, {{ silent: true }}));
                                    rebuildAttachmentsIndex();
                                }}),
                                redo: () => mkHistory.runWithoutRecording(() => {{
                                    createdEntries.forEach(e => {{
                                        if (typeof e.idx === 'number' && e.idx >= arrows.length) {{
                                            while (arrows.length <= e.idx) arrows.push(null);
                                        }}
                                        const clone = cloneData(e.snapshot);
                                        arrows[e.idx] = clone;
                                        drawArrows([clone], {{ force: true }});
                                        rebuildAttachmentsIndex();
                                        if (clone.protbox_id_1 && clone.protbox_id_1_side) updateArrowPositions(clone.protbox_id_1, clone.protbox_id_1_side);
                                        if (clone.protbox_id_2 && clone.protbox_id_2_side) updateArrowPositions(clone.protbox_id_2, clone.protbox_id_2_side);
                                        const aid = arrowIdFromIndex(e.idx);
                                        updateAttachedArrows(aid, 'start');
                                        updateAttachedArrows(aid, 'end');
                                    }});
                                }})
                            }};
                            mkHistory.recordAction(entry);
                        }}
                    }} catch (err) {{}}
                    return created;
                }};
                autoConnectSelectedProtboxes = autoConnectSelectedProtboxes || (() => autoConnectSelectedProtboxesWith(
                    (fromId, toId) => createInteractionBetweenProtboxes(fromId, toId, 'arrow'),
                    'auto_connect_result'
                ));
                autoConnectSelectedProtboxesShortest = autoConnectSelectedProtboxesShortest || (() => autoConnectSelectedProtboxesWith(
                    (fromId, toId) => createInteractionBetweenProtboxes(fromId, toId, 'arrow', {{ side_mode: 'shortest', buffer: 3 }}),
                    'auto_connect_shortest_result'
                ));
                const ensureArrowBetweenSelected = (type, opts = {{}}) => {{
                    if (selectedProtIds.length !== 2) return null;
                    const [a, b] = selectedProtIds;
                    let arrowId = findArrowBetweenProtboxes(a, b);
                    if (!arrowId) {{
                        createInteractionBetweenProtboxes(a, b, type, opts);
                        arrowId = arrowIdFromIndex(arrows.length - 1);
                    }} else {{
                        const arrow = getArrowById(arrowId);
                        if (arrow) {{
                            arrow.line = type;
                            if (opts.dashed !== undefined) arrow.dashed = opts.dashed;
                            updateArrowVisual(arrowId);
                            translateArrowByDelta(arrowId, 0, 0);
                            rebuildAttachmentsIndex();
                            updateAttachedArrows(arrowId, 'start');
                            updateAttachedArrows(arrowId, 'end');
                        }}
                    }}
                    return arrowId;
                }};
                if (e.ctrlKey && !targetEditable) {{
                    if (keyLower === 'a' && e.shiftKey && selectedProtIds.length >= 2) {{ e.preventDefault(); autoConnectSelectedProtboxesShortest?.(); return; }}
                    if (keyLower === 'a' && selectedProtIds.length >= 2) {{ e.preventDefault(); autoConnectSelectedProtboxes(); return; }}
                    if (keyLower === 'a' && !e.shiftKey && selectionMap.size === 0) {{ e.preventDefault(); setArrowPlacementMode(arrowPlacementMode === 'arrow' ? null : 'arrow'); return; }}
                    if (keyLower === 'i' && selectedProtIds.length === 2) {{ e.preventDefault(); ensureArrowBetweenSelected('inhibition'); return; }}
                    if (keyLower === 'l' && selectedProtIds.length === 2) {{ e.preventDefault(); ensureArrowBetweenSelected('line'); return; }}
                    if (keyLower === 'd') {{
                        if (selectedProtIds.length === 2) {{
                            e.preventDefault();
                            const aid = findArrowBetweenProtboxes(selectedProtIds[0], selectedProtIds[1]);
                            if (aid) toggleDashForArrowId(aid);
                            return;
                        }} else if (selectedArrowId) {{
                            e.preventDefault();
                            toggleDashForArrowId(selectedArrowId);
                            return;
                        }}
                    }}
                    if (keyLower === 'f') {{
                        if (selectedProtIds.length === 2) {{
                            e.preventDefault();
                            const aid = findArrowBetweenProtboxes(selectedProtIds[0], selectedProtIds[1]);
                            if (aid) flipArrowId(aid);
                            return;
                        }} else if (selectedArrowId) {{
                            e.preventDefault();
                            flipArrowId(selectedArrowId);
                            return;
                        }}
                    }}
                    if (keyLower === 's') {{
                        if (selectedProtIds.length === 2) {{
                            e.preventDefault();
                            const aid = findArrowBetweenProtboxes(selectedProtIds[0], selectedProtIds[1]) || ensureArrowBetweenSelected('arrow');
                            if (aid) cycleTypeForArrowId(aid);
                            return;
                        }} else if (selectedArrowId) {{
                            e.preventDefault();
                            cycleTypeForArrowId(selectedArrowId);
                            return;
                        }}
                    }}
                }}
                if (e.key === 'Escape') {{
                    e.preventDefault();
                    if (arrowPlacementMode) {{
                        setArrowPlacementMode(null);
                        return;
                    }}
                    exitGroupEditMode();
                    deselectElement();
                    return;
                }}
                if (!selectedElement) return;
                // Each pathway viewer installs a document-level shortcut
                // listener. The selection variables are shared by the inline
                // viewer scripts, so only the listener that owns the selected
                // SVG element may apply its local movement/group data.
                if (!selectedElement.node || !container.contains(selectedElement.node)) return;
                if (selectedType === 'text-box' && e.key === 'Enter') {{
                    if (isEditableTarget(e.target)) return;
                    e.preventDefault();
                    enterTextEditMode(selectedId, {{ selectAll: false }});
                    return;
                }}
                let deltaX = 0, deltaY = 0, moveAmount = e.shiftKey ? 10 : 1;
                if (e.key === 'ArrowUp') {{ deltaY = -moveAmount; e.preventDefault(); }}
                else if (e.key === 'ArrowDown') {{ deltaY = moveAmount; e.preventDefault(); }}
                else if (e.key === 'ArrowLeft') {{ deltaX = -moveAmount; e.preventDefault(); }}
                else if (e.key === 'ArrowRight') {{ deltaX = moveAmount; e.preventDefault(); }}
                else return;
                if (deltaX !== 0 || deltaY !== 0) {{
                    if (mkHistory && trackableMoveTypes.has(selectedType)) {{
                        mkHistory.captureInstantMove({{
                            element: selectedElement,
                            type: selectedType,
                            id: selectedId,
                            protboxId: selectedProtboxId
                        }}, () => moveSelectedElement(deltaX, deltaY));
                    }} else {{
                        moveSelectedElement(deltaX, deltaY);
                    }}
                }}
            }};
            container.__mkViewerKeyboardHandler = viewerKeyboardHandler;
            document.addEventListener('keydown', viewerKeyboardHandler);
            if (container.__mkViewerKeyboardKeyupHandler) {{
                document.removeEventListener('keyup', container.__mkViewerKeyboardKeyupHandler);
            }}
            const viewerKeyboardKeyupHandler = (e) => {{
                if (e.key === 'Shift') {{
                    shiftKeyDown = false;
                    clearAlignmentGuides();
                }}
            }};
            container.__mkViewerKeyboardKeyupHandler = viewerKeyboardKeyupHandler;
            document.addEventListener('keyup', viewerKeyboardKeyupHandler);
            draw.node.addEventListener('click', e => {{
                if (suppressNextBackgroundClick) {{
                    suppressNextBackgroundClick = false;
                    return;
                }}
                if (isBackgroundTarget(e.target)) {{
                    if (isTextEditing) {{
                        exitTextEditMode(true);
                    }}
                    deselectElement();
                }}
            }});
            draw.node.addEventListener('mousedown', startPanning);
            document.addEventListener('mousemove', pan);
            document.addEventListener('mouseup', endPanning);
            getCanvasEl().addEventListener('wheel', handleWheel, {{ passive: false }});
            document.getElementById('reset-view')?.addEventListener('click', resetView);
            const controlsContainer = document.querySelector('#svgCanvas .canvas-controls');
            if (controlsContainer) {{
                controlsContainer.style.display = '';
            }}
            const undoBtn = document.getElementById('undo-action');
            const redoBtn = document.getElementById('redo-action');
            if (mkHistory) {{
                mkHistory.attachButtons({{ undo: undoBtn, redo: redoBtn }});
            }}
            if (canvas) {{
                const focusCanvas = () => {{
                    try {{
                        canvas.focus({{ preventScroll: true }});
                    }} catch (focusErr) {{
                        try {{ canvas.focus(); }} catch (ignore) {{}}
                    }}
                }};
                if (!canvas.hasAttribute('data-mk-focus-listener')) {{
                    canvas.setAttribute('data-mk-focus-listener', '1');
                    canvas.addEventListener('mousedown', focusCanvas);
                    canvas.addEventListener('keydown', tryHandleDeleteShortcut, true);
                    canvas.addEventListener('keydown', tryHandleHistoryShortcut, true);
                    window.addEventListener('keydown', tryHandleDeleteShortcut, true);
                    window.addEventListener('keydown', tryHandleHistoryShortcut, true);
                }}
                focusCanvas();
            }}
            const textOffsetY = -14.5;
            function capturePtmSnapshot(protboxId, meta) {{
                if (!protboxId || !meta) return null;
                const shapeId = ptmElementId(protboxId, meta.uniprot, meta.ptmKey, 'shape');
                const labelId = ptmElementId(protboxId, meta.uniprot, meta.ptmKey, 'label');
                const symbolId = ptmElementId(protboxId, meta.uniprot, meta.ptmKey, 'symbol');
                const shapeEl = ensureElementForId(shapeId);
                if (!shapeEl) return null;
                const shapePos = captureElementPosition(shapeEl, 'ptm-shape');
                if (!shapePos) return null;
                const labelEl = ensureElementForId(labelId);
                const symbolEl = ensureElementForId(symbolId);
                const snapshot = {{
                    protbox_id: protboxId,
                    uniprot: meta.uniprot,
                    ptm_key: meta.ptmKey,
                    shape: shapePos
                }};
                if (labelEl) {{
                    const rawX = toCoordinateNumber(labelEl.x && labelEl.x());
                    const rawY = toCoordinateNumber(labelEl.y && labelEl.y());
                    const usesCenterBaseline = labelEl.attr && String(labelEl.attr('dominant-baseline') || '') === 'central';
                    snapshot.label = {{
                        x: rawX,
                        y: usesCenterBaseline ? rawY : rawY - textOffsetY,
                        center: resolveLabelCenteringFromElement(labelEl)
                    }};
                }}
                if (symbolEl) {{
                    const rawX = toCoordinateNumber(symbolEl.x && symbolEl.x());
                    const rawY = toCoordinateNumber(symbolEl.y && symbolEl.y());
                    const isImageSymbol = String(symbolEl.type || symbolEl.node?.nodeName || '').toLowerCase() === 'image';
                    const usesCenterBaseline = symbolEl.attr && String(symbolEl.attr('dominant-baseline') || '') === 'central';
                    const symbolWidth = isImageSymbol ? toCoordinateNumber(symbolEl.width && symbolEl.width()) : null;
                    const symbolHeight = isImageSymbol ? toCoordinateNumber(symbolEl.height && symbolEl.height()) : null;
                    snapshot.symbol = {{
                        x: isImageSymbol && symbolWidth !== null ? rawX + (symbolWidth / 2) : rawX,
                        y: isImageSymbol && symbolHeight !== null ? rawY + (symbolHeight / 2) : (usesCenterBaseline ? rawY : rawY - textOffsetY)
                    }};
                }}
                return snapshot;
            }}
            const ensureProteinRecord = (uniprot) => {{
                if (!uniprot) return null;
                if (!proteinData[uniprot] && proteinCatalog[uniprot]) {{
                    try {{
                        proteinData[uniprot] = JSON.parse(JSON.stringify(proteinCatalog[uniprot]));
                    }} catch (err) {{
                        console.warn('Failed to clone catalog entry for', uniprot, err);
                        proteinData[uniprot] = proteinCatalog[uniprot];
                    }}
                }}
                return proteinData[uniprot];
            }};

            const spawnPtmForProtbox = (protboxId, uniprot, ptmKey, options = {{}}) => {{
                const protein = ensureProteinRecord(uniprot);
                const ptm = protein?.PTMs?.[ptmKey];
                if (!protein || !ptm) return false;
                const rect = draw.find(`[data-id="${{protboxId}}"]`)[0];
                if (!rect) return false;
                const isPrimaryForProtein = isPrimaryProtbox(protboxId, uniprot);
                const entries = elementGroups[protboxId] || (elementGroups[protboxId] = []);
                const shapeIdToRemove = ptmElementId(protboxId, uniprot, ptmKey, 'shape');
                const labelIdToRemove = ptmElementId(protboxId, uniprot, ptmKey, 'label');
                const symbolIdToRemove = ptmElementId(protboxId, uniprot, ptmKey, 'symbol');
                const idsToRemove = [
                    shapeIdToRemove,
                    labelIdToRemove,
                    symbolIdToRemove
                ];
                if (entries.length) {{
                    elementGroups[protboxId] = entries.filter(entry => {{
                        const entryId = entry?.element?.attr ? entry.element.attr('data-id') : null;
                        const entryShapeId = entry?.element?.attr ? entry.element.attr('data-ptm-shape-id') : null;
                        if ((entryId && idsToRemove.includes(entryId)) || entryShapeId === shapeIdToRemove) {{
                            try {{ entry.element.remove(); }} catch (remErr) {{}}
                            return false;
                        }}
                        return true;
                    }});
                }}
                const workingEntries = elementGroups[protboxId] || (elementGroups[protboxId] = []);
                const pbX = rect.x();
                const pbY = rect.y();
                const pbWidth = rect.width();
                const pbHeight = rect.height();
                const spacing = settings.ptm_circle_spacing || 4;
                protboxSnapPoints[protboxId] = buildProtboxSnapMap(pbX, pbY, pbWidth, pbHeight, spacing);
                const snapPoints = protboxSnapPoints[protboxId];
                const preferredSnapKeyRaw = options?.preferredSnapKey || null;
                const preferredSnapKey = isAutomaticPtmPositionBlocked(protboxId, preferredSnapKeyRaw) ? null : preferredSnapKeyRaw;
                const fixedPosition = options?.fixedPosition || null;
                const forceCenterSpawn = options?.spawnInCenter === true;
                const snapshotSeed = options?.snapshot || null;
                const recordHistory = options?.recordHistory !== false;
                const existingOverride = getPtmOverride(protboxId, uniprot, ptmKey);
                const existingOverridePosKey = isBlockedPtmPosition(existingOverride?.ptm_position) ? null : (existingOverride?.ptm_position || null);
                const occupiedSnapKeys = collectOccupiedSnapKeys(protboxId);
                const ptmMeta = {{ uniprot, ptmKey }};
                let snapChoice = null;
                if (!snapshotSeed?.shape) {{
                    if (fixedPosition && fixedPosition.x !== undefined && fixedPosition.y !== undefined) {{
                        snapChoice = {{ x: fixedPosition.x, y: fixedPosition.y, key: isBlockedPtmPosition(fixedPosition.key) ? null : (fixedPosition.key || null) }};
                    }} else if (!preferredSnapKey && existingOverride && toFiniteNumber(existingOverride.shape_x) !== null && toFiniteNumber(existingOverride.shape_y) !== null && !isAutomaticPtmPositionBlocked(protboxId, existingOverride?.ptm_position) && !occupiedSnapKeys.has(String(existingOverridePosKey || '').toUpperCase())) {{
                        const overrideX = toFiniteNumber(existingOverride.shape_x);
                        const overrideY = toFiniteNumber(existingOverride.shape_y);
                        if (overrideX !== null && overrideY !== null) {{
                            snapChoice = {{
                                x: overrideX,
                                y: overrideY,
                                key: existingOverridePosKey
                            }};
                        }}
                    }} else if (!forceCenterSpawn && preferredSnapKey && snapPoints?.[preferredSnapKey] && !occupiedSnapKeys.has(String(preferredSnapKey).toUpperCase())) {{
                        snapChoice = {{ ...snapPoints[preferredSnapKey], key: preferredSnapKey }};
                    }} else if (!forceCenterSpawn && snapPoints) {{
                        const free = pickFreeSnap(protboxId, ptmSnapRadius, existingOverride && isBlockedPtmPosition(existingOverride?.ptm_position) ? getBlockedPtmReplacementOrder(existingOverride.ptm_position) : [], occupiedSnapKeys);
                        if (free) snapChoice = free;
                    }}
                }}
                const centerX = pbX + pbWidth / 2;
                const centerY = pbY + pbHeight / 2;
                let newX, newY, posKey = null;
                if (snapshotSeed?.shape && snapshotSeed.shape.x !== undefined && snapshotSeed.shape.y !== undefined) {{
                    newX = snapshotSeed.shape.x;
                    newY = snapshotSeed.shape.y;
                    posKey = snapshotSeed.shape.posKey || null;
                }} else if (snapChoice) {{
                    newX = snapChoice.x;
                    newY = snapChoice.y;
                    posKey = snapChoice.key || preferredSnapKey || existingOverridePosKey || null;
                }} else if (forceCenterSpawn) {{
                    newX = centerX;
                    newY = centerY;
                }} else {{
                    // Automatic placement uses this protein's remaining named slots.
                    // Both datasets share occupiedSnapKeys; there is no spatial reflow.
                    return false;
                }}
                const radius = settings.ptm_circle_radius || 5;
                const ptmOutline = entityOutlineColor(ptm);
                const {{ shapeObj }} = createPtmShapeObject(ptm, newX, newY, ptmOutline);
                const shapeId = ptmElementId(protboxId, uniprot, ptmKey, 'shape');
                shapeObj.attr({{
                    'data-id': shapeId,
                    'data-type': 'ptm-shape',
                    'data-protbox-id': protboxId,
                    'data-tooltip': ptm.tooltip || '',
                    'data-tooltip-html': ptm.tooltip_html || '',
                    ...(posKey ? {{ 'data-pos-key': posKey }} : {{}})
                }});
                bindPtmTooltipHover(shapeObj, ptm);
                workingEntries.push({{ element: shapeObj, offsetX: newX - pbX, offsetY: newY - pbY, jsonX: newX, jsonY: newY }});
                syncPtmShapeSegments(protboxId, shapeId, ptm, shapeObj);
                makeDraggable(shapeObj, 'ptm-shape', shapeId, protboxId);
                bindPtmContextMenu(shapeObj, protboxId, ptmMeta);
                const resetLabel = options?.resetLabelPosition || false;
                const resetSymbol = options?.resetSymbolPosition || false;
                const resolveCoord = (value, fallback, forceReset) => (forceReset || value === undefined || value === null) ? fallback : value;
                const forceCenterPlacement = forceCenterSpawn && !existingOverride;
                const labelPosKey = (posKey || ptm.ptm_position || '');
                const ld = labelDefaults[labelPosKey] || [];
                const defaultLabelX = newX + (typeof ld[0] === 'number' ? ld[0] : 0);
                const defaultLabelY = newY + (typeof ld[1] === 'number' ? ld[1] : 0);
                const labelFallbackY = forceCenterPlacement ? (newY - 10 - textOffsetY) : defaultLabelY;
                const labelSnapshot = snapshotSeed?.label;
                const symbolSnapshot = snapshotSeed?.symbol;
                const labelCenteringValue = labelSnapshot?.center || existingOverride?.label_centering || ptm.label_centering || (ld[2] || 'center');
                const labelX = (labelSnapshot && labelSnapshot.x !== undefined)
                    ? labelSnapshot.x
                    : resolveCoord(existingOverride?.label_x ?? ptm.label_x, defaultLabelX, resetLabel || forceCenterPlacement);
                const labelY = (labelSnapshot && labelSnapshot.y !== undefined)
                    ? labelSnapshot.y
                    : resolveCoord(existingOverride?.label_y ?? ptm.label_y, labelFallbackY, resetLabel || forceCenterPlacement);
                if (!shouldUseInternalTemporalPtmText(ptm) && ptm.label) {{
                    const labelColor = Array.isArray(ptm.label_color) && ptm.label_color.length === 3 ? `rgb(${{ptm.label_color.join(',')}})` : 'black';
                    const labelCenter = labelCenteringValue.toLowerCase();
                    const textAnchor = anchorMap[labelCenter] || 'middle';
                const labelText = protboxGroup.text(ptm.label).font({{
                        size: settings.ptm_label_size || 10,
                        family: settings.ptm_label_font || 'Arial',
                        anchor: textAnchor,
                        leading: '1.2em'
                    }}).fill(labelColor).attr({{
                        x: labelX,
                        y: labelY,
                        'dominant-baseline': 'central',
                        'data-id': ptmElementId(protboxId, uniprot, ptmKey, 'label'),
                        'data-type': 'ptm-label',
                        'data-ptm-shape': shapeObj.attr('data-ptm-shape'),
                        'data-pos-key': posKey || '',
                        'data-protbox-id': protboxId
                    }});
                applyPtmLabelDistance(labelText.node);
                workingEntries.push({{ element: labelText, offsetX: labelX - pbX, offsetY: labelY - pbY, jsonX: labelX, jsonY: labelY }});
                bindPtmTooltipHover(labelText, ptm);
                makeDraggable(labelText, 'ptm-label', ptmElementId(protboxId, uniprot, ptmKey, 'label'), protboxId);
                bindPtmContextMenu(labelText, protboxId, ptmMeta);
                }}
                const symbolX = (symbolSnapshot && symbolSnapshot.x !== undefined)
                    ? symbolSnapshot.x
                    : resolveCoord(existingOverride?.symbol_x ?? ptm.symbol_x, newX, resetSymbol);
                const symbolY = (symbolSnapshot && symbolSnapshot.y !== undefined)
                    ? symbolSnapshot.y
                    : resolveCoord(existingOverride?.symbol_y ?? ptm.symbol_y, newY, resetSymbol);
                if (!shouldUseInternalTemporalPtmText(ptm) && (ptm.symbol || ptm.symbol_icon)) {{
                    const symbolId = ptmElementId(protboxId, uniprot, ptmKey, 'symbol');
                    const symbolSizeRaw = Number(ptm.symbol_size || settings.ptm_label_size || 10);
                    const symbolSize = Number.isFinite(symbolSizeRaw) && symbolSizeRaw > 0 ? symbolSizeRaw : 10;
                    if (ptm.symbol_icon) {{
                        const symbolImage = protboxGroup.image(ptm.symbol_icon)
                            .size(symbolSize, symbolSize)
                            .move(symbolX - (symbolSize / 2), symbolY - (symbolSize / 2))
                            .attr({{
                                'data-id': symbolId,
                                'data-type': 'ptm-symbol',
                                'pointer-events': 'none',
                                'data-protbox-id': protboxId
                            }});
                        workingEntries.push({{
                            element: symbolImage,
                            offsetX: (symbolX - (symbolSize / 2)) - pbX,
                            offsetY: (symbolY - (symbolSize / 2)) - pbY,
                            jsonX: symbolX,
                            jsonY: symbolY
                        }});
                    }} else {{
                        const symbolColor = Array.isArray(ptm.symbol_color) && ptm.symbol_color.length === 3 ? `rgb(${{ptm.symbol_color.join(',')}})` : 'black';
                const symbolText = protboxGroup.text(ptm.symbol).font({{
                            size: symbolSize,
                            family: ptm.symbol_font || settings.ptm_label_font || 'Arial',
                            anchor: 'middle',
                            leading: '1.2em'
                        }}).fill(symbolColor).attr({{
                            x: symbolX,
                            y: symbolY,
                            'dominant-baseline': 'central',
                            'data-id': symbolId,
                            'data-type': 'ptm-symbol',
                            'pointer-events': 'none',
                            'data-protbox-id': protboxId
                        }});
                    workingEntries.push({{ element: symbolText, offsetX: symbolX - pbX, offsetY: symbolY - pbY, jsonX: symbolX, jsonY: symbolY }});
                    }}
                }}
                if (isPrimaryForProtein) {{
                    ptm.shape_x = newX;
                    ptm.shape_y = newY;
                    ptm.ptm_position = posKey || null;
                    ptm.label_x = labelX;
                    ptm.label_y = labelY;
                    ptm.symbol_x = symbolX;
                    ptm.symbol_y = symbolY;
                }}
                recordPtmOverride(protboxId, uniprot, ptmKey, {{
                    placement_automatic: true,
                    shape_x: newX,
                    shape_y: newY,
                    ptm_position: posKey || null,
                    label_x: labelX,
                    label_y: labelY,
                    label_centering: labelCenteringValue,
                    symbol_x: symbolX,
                    symbol_y: symbolY,
                    hidden: false
                }});
                updateHandleDists(protboxId);
                Shiny?.setInputValue('ptm_spawned', {{
                    protbox_id: protboxId,
                    uniprot,
                    ptm_key: ptmKey,
                    shape_x: newX,
                    shape_y: newY,
                    ptm_position: posKey || null,
                    label_x: labelX,
                    label_y: labelY,
                    label_centering: labelCenteringValue,
                    symbol_x: symbolX,
                    symbol_y: symbolY,
                    hidden: false
                }}, {{ priority: 'event' }});
                if (mkHistory && recordHistory) {{
                    const ptmSnapshot = {{
                        protbox_id: protboxId,
                        uniprot,
                        ptm_key: ptmKey,
                        shape: {{ x: newX, y: newY, posKey: posKey || null }}
                    }};
                    if (ptm.label) {{
                        ptmSnapshot.label = {{ x: labelX, y: labelY, center: labelCenteringValue }};
                    }}
                    if (ptm.symbol) {{
                        ptmSnapshot.symbol = {{ x: symbolX, y: symbolY }};
                    }}
                    const entry = {{
                        kind: 'ptm-add',
                        snapshot: ptmSnapshot
                    }};
                    entry.handlers = {{
                        undo: () => mkHistory.runWithoutRecording(() => {{
                            deletePtmFromProtbox(protboxId, ptmMeta, {{ suppressHistory: true }});
                        }}),
                        redo: () => mkHistory.runWithoutRecording(() => {{
                            spawnPtmForProtbox(protboxId, uniprot, ptmKey, {{
                                recordHistory: false,
                                snapshot: ptmSnapshot
                            }});
                        }})
                    }};
                    mkHistory.recordAction(entry);
                }}
                return true;
            }};
            console.log('m3: about to render protBoxes, count =', Array.isArray(protBoxes) ? protBoxes.length : 0);
            try {{ var dbgEl2 = document.getElementById('debug_json'); if (dbgEl2) dbgEl2.textContent = 'Rendering protboxes: ' + (Array.isArray(protBoxes) ? protBoxes.length : 0); }} catch(e){{}}
            // Read box preview stretch factor (server provides under _box_preview.y_stretch)
            const boxPreview = data._box_preview || {{}};
            const boxYStretch = typeof boxPreview.y_stretch === 'number' ? boxPreview.y_stretch : (boxPreview.y_stretch ? Number(boxPreview.y_stretch) : 1.0);
            const ptmOverflowEntries = [];
            const renderProtbox = (pb, index) => {{ 
                try {{
                    const id = pb.protbox_id || `unknown_${{index}}`, x = pb.x || 0, y = pb.y || 0, width = pb.width || 46, height = pb.height || 17;
                    // Apply Y-stretch to the box *position* only (do not alter height)
                    const yPos = Math.round(y * boxYStretch);
                    let selectedUniprot = pb.selected_uniprot || pb.proteins?.[0] || '';
                    currentSelected[id] = selectedUniprot;
                    let protein = proteinForProtbox(id, selectedUniprot);
                    const overrideMap = pb?.ptm_overrides?.[selectedUniprot] || null;
                    const isPrimaryForProtein = isPrimaryProtbox(id, selectedUniprot);
                    let label = debugMode ? String(id) : (protein.label || pb.backup_label || 'Unknown');
                    const selectableProteins = [...new Set(Array.isArray(pb.proteins) ? pb.proteins.filter(Boolean) : [])]
                        .filter(uid => proteinData[uid]?.ptm_only_protein || Object.entries(proteinData[uid] || {{}}).some(([key, raw]) =>
                            /^fold_change_[0-9]+$/.test(key) && raw !== null && raw !== undefined && raw !== '' && Number.isFinite(Number(raw))));
                    const candidateCount = Math.max(Number(pb.candidate_protein_count || 0), selectableProteins.length);
                    let labelColor = protein.label_color || [0, 0, 0];
                    elementGroups[id] = [];
                    const outlineRgb = proteinOutlineColor(protein);
                    const labelRgb = labelRuleColor(protein, 'protein')
                        || (Array.isArray(labelColor) && labelColor.length === 3 && labelColor.every(c => typeof c === 'number' && c >= 0 && c <= 255) ? `rgb(${{labelColor.join(',')}})` : 'black');
                    const baseTip = (pb && pb.tooltip) || (protein && protein.tooltip) || '';
                    const rect = protboxGroup.rect(width, height).move(x, yPos).fill(entityColor(protein)).stroke({{ color: outlineRgb, width: protOutlineWidth }}).attr({{ 'data-id': id, 'data-type': 'prot-box', 'data-tooltip': baseTip, 'pointer-events': 'all' }});
                    // Tooltip handlers for prot-box
                    rect.node.addEventListener('mouseenter', e => {{
                        const tip = rect.attr('data-tooltip') || '';
                        if (hoverTooltipsAllowed() && tip) {{
                            scheduleTooltipShow(tip, false, e);
                        }}
                    }});
                    rect.node.addEventListener('mousemove', e => {{
                        if (hoverTooltipsAllowed()) moveTooltipFromEvent(e);
                    }});
                    rect.node.addEventListener('mouseleave', () => {{ hideTooltipNow(); }});
                    const text = protboxGroup.text(label).font({{ size: settings.prot_label_size || 12, family: settings.prot_label_font || 'Arial', anchor: 'middle', leading: '1.2em' }}).fill(labelRgb).attr({{ x: x + width / 2, y: yPos + height / 2, 'dominant-baseline': 'central', 'data-protbox-id': id, 'data-id': id + '_label', 'data-type': 'prot-label', 'pointer-events': 'none' }});
                    elementGroups[id].push({{ element: text, offsetX: width / 2, offsetY: height / 2, jsonX: x + width / 2, jsonY: y + height / 2 }});
                    if (candidateCount > 1) {{
                        badgedProtboxIds.add(String(id));
                        const badgeX = x, badgeY = yPos; // centred on the box's top-left corner
                        const badgeCircle = badgeLayer.circle(12).center(badgeX, badgeY).fill('#1d4ed8').stroke({{ color: '#ffffff', width: 1.2 }}).attr({{ 'data-id': id + '_multi_protein', 'data-type': 'multi-protein-indicator', 'pointer-events': 'none' }});
                        const badgeText = badgeLayer.text(candidateCount > 9 ? '9+' : String(candidateCount)).font({{ size: 7, family: 'Arial', weight: 'bold', anchor: 'middle' }}).fill('#ffffff').attr({{ x: badgeX, y: badgeY, 'dominant-baseline': 'central', 'data-id': id + '_multi_protein_count', 'data-type': 'multi-protein-indicator', 'pointer-events': 'none' }});
                        elementGroups[id].push({{ element: badgeCircle, offsetX: 0, offsetY: 0, jsonX: badgeX, jsonY: badgeY }});
                        elementGroups[id].push({{ element: badgeText, offsetX: 0, offsetY: 0, jsonX: badgeX, jsonY: badgeY }});
                    }}
                    const ptmDataOwner = String(pb?.selected_uniprot || pb?.proteins?.[0] || '');
                    const hasOwnPtmData = Object.prototype.hasOwnProperty.call(pb || {{}}, 'ptm_data') &&
                        ptmDataOwner === String(selectedUniprot) && pb.ptm_data && typeof pb.ptm_data === 'object';
                    const availablePtms = hasOwnPtmData ? pb.ptm_data : (protein.PTMs || {{}});
                    const availablePtmKeys = Object.keys(availablePtms || {{}});
                    if (availablePtmKeys.length) {{
                        const markerX = x + width - 4.5;
                        const markerY = yPos + 5.5;
                        const marker = protboxGroup.text('*').font({{ size: 9, family: 'Arial', weight: 'bold', anchor: 'middle' }}).fill('#000000').stroke({{ color: '#ffffff', width: 1.25, linejoin: 'round' }}).attr({{
                            x: markerX, y: markerY, 'dominant-baseline': 'central', 'paint-order': 'stroke fill', 'stroke-opacity': 0.6,
                            'data-id': id + '_ptm_overflow', 'data-type': 'ptm-overflow-indicator', 'pointer-events': 'none'
                        }});
                        elementGroups[id].push({{ element: marker, offsetX: width - 4.5, offsetY: 5.5, jsonX: markerX, jsonY: y + 5.5 }});
                        ptmOverflowEntries.push({{ marker, protboxId: id, uniprot: selectedUniprot, keys: availablePtmKeys }});
                    }}
                    syncProtboxSegments(id, protein, rect, x, yPos, width, height);
                    makeDraggable(rect, 'prot-box', id, id);
                    const spacing = settings.ptm_circle_spacing || 4;
                    protboxSnapPoints[id] = buildProtboxSnapMap(x, yPos, width, height, spacing);
                    const claimedSnapKeys = new Set();
                    let northHas = false, southHas = false, westHas = false, eastHas = false;
                    if (selectedUniprot && selectedUniprot in proteinData) {{
                        const ptmDataOwner = String(pb?.selected_uniprot || pb?.proteins?.[0] || '');
                        const hasProtboxPtmData = Object.prototype.hasOwnProperty.call(pb || {{}}, 'ptm_data') &&
                            ptmDataOwner === String(selectedUniprot) && pb.ptm_data && typeof pb.ptm_data === 'object';
                        const proteinPtms = hasProtboxPtmData ? pb.ptm_data : (proteinData[selectedUniprot].PTMs || {{}});
                        const overrideMapForProt = overrideMap || {{}};
                        const requestedPtmKeys = pb.explicit_ptm_selection === true
                            ? new Set((Array.isArray(pb.requested_ptm_keys) ? pb.requested_ptm_keys : []).map(String))
                            : null;
                        for (const [ptm_key, ptm] of Object.entries(proteinPtms)) {{
                            if (!ptm_key || !ptm) continue;
                            const override = overrideMapForProt[ptm_key] || null;
                            // A site-specific Add Objects request has the full inventory
                            // for its menu, but initially draws only the requested sites.
                            // A later manual spawn records an override and remains visible.
                            if (requestedPtmKeys && !requestedPtmKeys.has(String(ptm_key)) && !override) continue;
                            if (!isPrimaryForProtein && !override && !hasProtboxPtmData) {{
                                continue;
                            }}
                            if (override?.hidden) {{
                                continue;
                            }}
                            const ptmMeta = {{ uniprot: selectedUniprot, ptmKey: ptm_key }};
                            const rawPosKey = override && Object.prototype.hasOwnProperty.call(override,'ptm_position') ? (override.ptm_position || '') : (ptm.ptm_position || '');
                            const blockedPosKey = (isBlockedPtmPosition(rawPosKey) ||
                                (override?.placement_automatic !== false && isAutomaticPtmPositionBlocked(id, rawPosKey))) ? rawPosKey : null;
                            const normalizedRawPosKey = String(rawPosKey || '').toUpperCase();
                            let effectiveShapeX = resolvePtmShapeCoordinate(override, ptm, 'shape_x');
                            let effectiveShapeY = resolvePtmShapeCoordinate(override, ptm, 'shape_y');
                            const storedShapeX = effectiveShapeX;
                            const storedShapeY = effectiveShapeY;
                            let effectivePosKey = blockedPosKey ? '' : rawPosKey;
                            if (blockedPosKey) {{
                                const replacementSnap = pickFreeSnap(id, ptmSnapRadius, getBlockedPtmReplacementOrder(blockedPosKey), claimedSnapKeys);
                                if (replacementSnap) {{
                                    effectiveShapeX = replacementSnap.x;
                                    effectiveShapeY = replacementSnap.y;
                                    effectivePosKey = replacementSnap.key || '';
                                }} else if (isBadgeGuardedPtmPosition(id, rawPosKey) && !isAutomaticPtmPositionBlockedIgnoringBadge(id, rawPosKey)) {{
                                    effectivePosKey = rawPosKey; // no free slot: keep W1 rather than drop the PTM
                                }} else continue;
                            }} else if (normalizedRawPosKey && claimedSnapKeys.has(normalizedRawPosKey)) {{
                                const replacementSnap = pickFreeSnap(id, ptmSnapRadius, [normalizedRawPosKey], claimedSnapKeys);
                                if (replacementSnap) {{
                                    effectiveShapeX = replacementSnap.x;
                                    effectiveShapeY = replacementSnap.y;
                                    effectivePosKey = replacementSnap.key || '';
                                }} else {{
                                    effectivePosKey = '';
                                }}
                            }}
                            if (effectiveShapeX === null || effectiveShapeY === null) {{
                                // Leave PTMs with no stored coordinates hidden until the user spawns them.
                                continue;
                            }}
                            // Multi-Comparison tag mode: choose a slot and label side clear of other objects.
                            const ptmTagPick = (override?.placement_automatic !== false && !override?.label_manual)
                                ? pickPtmTagPlacement(id, ptm, effectivePosKey || normalizedRawPosKey, claimedSnapKeys) : null;
                            if (ptmTagPick) {{
                                effectiveShapeX = ptmTagPick.x;
                                effectiveShapeY = ptmTagPick.y;
                                effectivePosKey = ptmTagPick.key;
                            }}
                            const ptmX = effectiveShapeX;
                            const ptmY = effectiveShapeY;
                            // Use the new slot's label layout when an automatic placement moves.
                            const shiftX = storedShapeX === null ? 0 : ptmX - storedShapeX;
                            const shiftY = storedShapeY === null ? 0 : ptmY - storedShapeY;
                            const automaticLabel = !override?.label_manual && (!override || override.placement_automatic === true);
                            const useNewLabelLayout = automaticLabel && effectivePosKey && effectivePosKey !== normalizedRawPosKey;
                            const isDiamond = String(ptm.shape || '').toLowerCase() === 'diamond';
                            const [labelDx, labelDy, defaultCentering] = labelDefaults[effectivePosKey] || [0, 0, 'center'];
                            const storedLabelX = useNewLabelLayout ? null : resolveCoordinate(override?.label_x, ptm.label_x);
                            const storedLabelY = useNewLabelLayout ? null : resolveCoordinate(override?.label_y, ptm.label_y);
                            let labelX = storedLabelX === null ? ptmX + labelDx : storedLabelX + shiftX;
                            let labelY = storedLabelY === null ? ptmY + labelDy : storedLabelY + shiftY;
                            let labelCenteringValue = useNewLabelLayout ? defaultCentering
                                : (override?.label_centering || ptm.label_centering || defaultCentering);
                            const storedSymbolX = resolveCoordinate(override?.symbol_x, ptm.symbol_x);
                            const storedSymbolY = resolveCoordinate(override?.symbol_y, ptm.symbol_y);
                            let symbolX = storedSymbolX !== null ? storedSymbolX + shiftX : ptmX;
                            let symbolY = storedSymbolY !== null ? storedSymbolY + shiftY : ptmY;
                            if (ptmTagPick) {{
                                // The tag starts at its left edge: label first, icon on the right.
                                labelX = ptmTagPick.labelX;
                                labelY = ptmTagPick.labelY;
                                labelCenteringValue = 'left';
                                symbolX = ptmTagPick.symbolX;
                                symbolY = ptmTagPick.symbolY;
                            }}
                            if (ptmTagPick || useNewLabelLayout || shiftX !== 0 || shiftY !== 0) {{
                                // Keep export/rebuild and later component edits in one coordinate frame.
                                recordPtmOverride(id, selectedUniprot, ptm_key, {{
                                    placement_automatic: override ? !!override.placement_automatic : true,
                                    shape_x: ptmX, shape_y: ptmY, ptm_position: effectivePosKey || null,
                                    label_x: labelX, label_y: labelY, label_centering: labelCenteringValue,
                                    symbol_x: symbolX, symbol_y: symbolY
                                }});
                            }}
                            // Apply same Y-stretch transformation to PTM positions so they align with their protbox
                            const adjPtmY = override?.coordinate_space === 'viewer' ? ptmY : Math.round(ptmY * boxYStretch);
                            const ptmOutline = entityOutlineColor(ptm);
                            const {{ shapeObj }} = createPtmShapeObject(ptm, ptmX, adjPtmY, ptmOutline);
                            const ptmShapeId = ptmElementId(id, selectedUniprot, ptm_key, 'shape');
                            shapeObj.attr({{
                                'data-id': ptmShapeId,
                                'data-type': 'ptm-shape',
                                'data-protbox-id': id,
                                'data-tooltip': (ptm && ptm.tooltip) || '',
                                'data-tooltip-html': (ptm && ptm.tooltip_html) || ''
                            }});
                            if (effectivePosKey) {{
                                shapeObj.attr({{ 'data-pos-key': effectivePosKey }});
                            }}
                            if (ptmTagPick?.crowded) shapeObj.attr({{ 'data-ptm-crowded': '' }});
                            bindPtmTooltipHover(shapeObj, ptm);
                            elementGroups[id].push({{ element: shapeObj, offsetX: ptmX - x, offsetY: ptmY - y, jsonX: ptmX, jsonY: ptmY }});
                            syncPtmShapeSegments(id, ptmShapeId, ptm, shapeObj);
                            makeDraggable(shapeObj, 'ptm-shape', ptmShapeId, id);
                            bindPtmContextMenu(shapeObj, id, ptmMeta);
                            const ptm_pos = effectivePosKey || '';
                            if (ptm_pos) {{
                                claimedSnapKeys.add(String(ptm_pos).toUpperCase());
                            }}
                            if (ptm_pos.startsWith('N')) northHas = true;
                            if (ptm_pos.startsWith('S')) southHas = true;
                            if (ptm_pos.startsWith('W')) westHas = true;
                            if (ptm_pos.startsWith('E')) eastHas = true;
                            if (!shouldUseInternalTemporalPtmText(ptm) && ptm.label) {{
                                const labelColor = Array.isArray(ptm.label_color) && ptm.label_color.length === 3 && ptm.label_color.every(c => typeof c === 'number' && c >= 0 && c <= 255) ? `rgb(${{ptm.label_color.join(',')}})` : 'black';
                                let adjLabelY = override?.coordinate_space === 'viewer' ? labelY : Math.round(labelY * boxYStretch);
                                const labelCenter = labelCenteringValue.toLowerCase();
                                const textAnchor = anchorMap[labelCenter] || 'middle';
                                const labelText = protboxGroup.text(ptm.label).font({{ size: settings.ptm_label_size || 10, family: settings.ptm_label_font || 'Arial', anchor: textAnchor, leading: '1.2em' }}).fill(labelColor).attr({{x:labelX,y:adjLabelY,'dominant-baseline':'central','data-id': ptmElementId(id, selectedUniprot, ptm_key, 'label'), 'data-type': 'ptm-label','data-ptm-shape':shapeObj.attr('data-ptm-shape'), 'data-pos-key':effectivePosKey || '', 'data-protbox-id': id }});
                                if (!ptmTagPick && isDiamond && ptm_pos === 'N3' && !override?.label_manual && override?.placement_automatic !== false) {{
                                    labelText.attr({{'text-anchor':'start'}});
                                    const bounds = labelText.bbox();
                                    const moveRight = Math.max(0, ptmX + 4 - bounds.x);
                                    if (moveRight) {{
                                        labelX += moveRight;
                                        labelText.attr({{x:labelX}});
                                    }}
                                }}
                                if (!ptmTagPick && isDiamond && ptm_pos === 'S1' && !override?.label_manual && override?.placement_automatic !== false) {{
                                    const labelBounds = labelText.bbox();
                                    const boxBounds = rect.bbox();
                                    const overlapsBox = labelBounds.x < boxBounds.x + boxBounds.width &&
                                        labelBounds.x + labelBounds.width > boxBounds.x &&
                                        labelBounds.y < boxBounds.y + boxBounds.height &&
                                        labelBounds.y + labelBounds.height > boxBounds.y;
                                    if (overlapsBox) {{
                                        const moveDown = boxBounds.y + boxBounds.height + 3 - labelBounds.y;
                                        adjLabelY += moveDown;
                                        labelY += override?.coordinate_space === 'viewer' ? moveDown : moveDown / boxYStretch;
                                        labelText.attr({{x:labelX,y:adjLabelY}});
                                    }}
                                }}
                                applyPtmLabelDistance(labelText.node);
                                elementGroups[id].push({{ element: labelText, offsetX: labelX - x, offsetY: labelY - y, jsonX: labelX, jsonY: labelY }});
                                bindPtmTooltipHover(labelText, ptm);
                                makeDraggable(labelText, 'ptm-label', ptmElementId(id, selectedUniprot, ptm_key, 'label'), id);
                                bindPtmContextMenu(labelText, id, ptmMeta);
                            }}
                            if (!shouldUseInternalTemporalPtmText(ptm) && (ptm.symbol || ptm.symbol_icon)) {{
                                const adjSymbolY = override?.coordinate_space === 'viewer' ? symbolY : Math.round(symbolY * boxYStretch);
                                const symbolId = ptmElementId(id, selectedUniprot, ptm_key, 'symbol');
                                const symbolSizeRaw = Number(ptm.symbol_size || settings.ptm_label_size || 10);
                                const symbolSize = Number.isFinite(symbolSizeRaw) && symbolSizeRaw > 0 ? symbolSizeRaw : 10;
                                if (ptm.symbol_icon) {{
                                    const symbolImage = protboxGroup.image(ptm.symbol_icon)
                                        .size(symbolSize, symbolSize)
                                        .move(symbolX - (symbolSize / 2), adjSymbolY - (symbolSize / 2))
                                        .attr({{ 'data-id': symbolId, 'data-type': 'ptm-symbol', 'pointer-events': 'none', 'data-protbox-id': id }});
                                    elementGroups[id].push({{
                                        element: symbolImage,
                                        offsetX: (symbolX - (symbolSize / 2)) - x,
                                        offsetY: (symbolY - (symbolSize / 2)) - y,
                                        jsonX: symbolX,
                                        jsonY: symbolY
                                    }});
                                }} else {{
                                    const symbolColor = Array.isArray(ptm.symbol_color) && ptm.symbol_color.length === 3 && ptm.symbol_color.every(c => typeof c === 'number' && c >= 0 && c <= 255) ? `rgb(${{ptm.symbol_color.join(',')}})` : 'black';
                                    const symbolText = protboxGroup.text(ptm.symbol).font({{ size: symbolSize, family: ptm.symbol_font || settings.ptm_label_font || 'Arial', anchor: 'middle', leading: '1.2em' }}).fill(symbolColor).attr({{x:symbolX,y:adjSymbolY,'dominant-baseline':'central','data-id': symbolId, 'data-type': 'ptm-symbol', 'pointer-events': 'none', 'data-protbox-id': id }});
                                    elementGroups[id].push({{ element: symbolText, offsetX: symbolX - x, offsetY: symbolY - y, jsonX: symbolX, jsonY: symbolY }});
                                }}
                            }}
                            if (!ptmTagPick) notePtmTagObstacles(id, selectedUniprot, ptm_key);
                        }}
                    }}
                                        const handleDistNorth = northHas ? 10 : 5;
                                        const handleDistSouth = southHas ? 10 : 5;
                                        const handleDistWest = westHas ? 10 : 5;
                                        const handleDistEast = eastHas ? 10 : 5;
                    elementGroups[id].push(...[ {{ element: handleGroup.line(x, yPos - handleDistNorth, x + width, yPos - handleDistNorth).stroke({{ color: 'red', width: 1 }}).attr({{ 'data-type': 'handle-line', 'data-id': id + '_north_line' }}) }}, {{ element: handleGroup.line(x, yPos + height + handleDistSouth, x + width, yPos + height + handleDistSouth).stroke({{ color: 'red', width: 1 }}).attr({{ 'data-type': 'handle-line', 'data-id': id + '_south_line' }}) }}, {{ element: handleGroup.line(x - handleDistWest, yPos, x - handleDistWest, yPos + height).stroke({{ color: 'red', width: 1 }}).attr({{ 'data-type': 'handle-line', 'data-id': id + '_west_line' }}) }}, {{ element: handleGroup.line(x + width + handleDistEast, yPos, x + width + handleDistEast, yPos + height).stroke({{ color: 'red', width: 1 }}).attr({{ 'data-type': 'handle-line', 'data-id': id + '_east_line' }}) }} ]);
                                        elementGroups[id].forEach(el => el.element.attr('data-type').startsWith('handle-') && el.element.hide());
                                        protboxHandleDists[id] = {{North: handleDistNorth,South: handleDistSouth,West: handleDistWest,East: handleDistEast}};
                                        // Use the stretched y-position when computing snap points / handle lines
                                        protboxSnapPoints[id] = buildProtboxSnapMap(x, yPos, width, height, spacing);
                                        for (const key in protboxSnapPoints[id]) {{
                                            const snapC = handleGroup.circle(4).cx(protboxSnapPoints[id][key].x).cy(protboxSnapPoints[id][key].y).fill('red').opacity(0.5).attr({{'data-type': 'ptm-snap-circle', 'data-pos-key': key, 'pointer-events': 'none'}});
                      elementGroups[id].push({{element: snapC}});
                      snapC.hide();
                    }}
                                        // Record the protbox's position using the stretched Y so other logic (arrows, attachments) uses the same coordinates
                                        protboxMap[id] = {{ x: x, y: yPos, width: width, height: height }};
                    rect.node.addEventListener('contextmenu', e => {{
                        e.preventDefault();
                        if (shouldShowGroupMenu('prot-box', id)) {{
                            showGroupingMenu(e, {{ mode: 'create' }});
                            return;
                        }}
                        const existingMenu = document.querySelector('.context-menu');
                        if (existingMenu) existingMenu.remove();
                        const menu = document.createElement('div');
                        menu.className = 'context-menu';
                        menu.style.position = 'absolute';
                        const menuPos = toContainerPosition(e);
                        menu.style.left = `${{menuPos.x + menuOffsetX}}px`;
                        menu.style.top = `${{menuPos.y + menuOffsetY}}px`;
                        menu.style.backgroundColor = 'white';
                        menu.style.border = '1px solid #ccc';
                        menu.style.padding = '2px 0';
                menu.style.fontSize = '12px';
                        menu.style.zIndex = '1000';
                        const ul = document.createElement('ul');
                        ul.style.listStyle = 'none';
                        ul.style.margin = '0';
                        ul.style.padding = '0';
                        const liProtein = document.createElement('li');
                        liProtein.textContent = 'Protein';
                        liProtein.style.padding = '4px 8px';
                        liProtein.style.cursor = 'pointer';
                        liProtein.style.position = 'relative';
                        const submenu = document.createElement('ul');
                        submenu.style.position = 'absolute';
                        submenu.style.left = '100%';
                        submenu.style.top = '0';
                        submenu.style.backgroundColor = 'white';
                        submenu.style.border = '1px solid #ccc';
                        submenu.style.padding = '0';
                        submenu.style.margin = '0';
                        submenu.style.display = 'none';
                        submenu.style.listStyle = 'none';
                        pb.proteins.forEach(uniprot => {{
                            const prot = proteinData[uniprot] || {{label: uniprot}};
                            const subLi = document.createElement('li');
                            subLi.style.padding = '4px 8px';
                            subLi.style.cursor = 'pointer';
                            subLi.style.display = 'flex';
                            subLi.style.alignItems = 'center';
                            subLi.style.gap = '8px';
                            const swatch = document.createElement('span');
                            swatch.style.display = 'inline-block';
                            swatch.style.width = '12px';
                            swatch.style.height = '12px';
                            swatch.style.border = '1px solid #ccc';
                            swatch.style.flexShrink = '0';
                            try {{
                                swatch.style.backgroundColor = entityColor(prot) || '#ccc';
                            }} catch (err) {{
                                swatch.style.backgroundColor = '#ccc';
                            }}
                            const labelSpan = document.createElement('span');
                            labelSpan.textContent = prot.label || uniprot;
                            subLi.appendChild(swatch);
                            subLi.appendChild(labelSpan);
                            if (uniprot === currentSelected[id]) subLi.style.fontWeight = 'bold';
                            subLi.addEventListener('click', () => {{
                                switchProtein(id, uniprot);
                                menu.remove();
                            }});
                            submenu.appendChild(subLi);
                        }});
                        // Genes the pathway lists for this node but the dataset lacks: shown, not selectable.
                        (Array.isArray(pb.unmatched_candidates) ? pb.unmatched_candidates : []).forEach(name => {{
                            const subLi = document.createElement('li');
                            Object.assign(subLi.style, {{ padding: '4px 8px', cursor: 'default', display: 'flex', alignItems: 'center', gap: '8px', color: '#888' }});
                            subLi.title = 'Listed for this node in the pathway, but not found in your data';
                            const swatch = document.createElement('span');
                            Object.assign(swatch.style, {{ display: 'inline-block', width: '12px', height: '12px', border: '1px dashed #bbb', flexShrink: '0' }});
                            const labelSpan = document.createElement('span');
                            labelSpan.textContent = String(name) + ' (not in your data)';
                            subLi.appendChild(swatch);
                            subLi.appendChild(labelSpan);
                            subLi.addEventListener('click', evt => evt.stopPropagation());
                            submenu.appendChild(subLi);
                        }});
                        liProtein.appendChild(submenu);
                        const bindProteinSubmenu = (item, panel, prepare = () => {{}}) => {{
                            panel.classList.add('protein-context-panel');
                            Object.assign(panel.style, {{width: 'max-content', whiteSpace: 'nowrap', maxHeight: '70vh', overflowY: 'auto'}});
                            const closeRow = document.createElement('li');
                            closeRow.style.display = 'none';
                            closeRow.style.textAlign = 'right';
                            closeRow.style.position = 'sticky';
                            closeRow.style.top = '0';
                            closeRow.style.background = 'white';
                            const close = document.createElement('button');
                            close.type = 'button';
                            close.textContent = '×';
                            close.setAttribute('aria-label', 'Close ' + item.firstChild.textContent + ' menu');
                            Object.assign(close.style, {{border: 'none', borderRadius: '50%', background: '#dc2626', color: 'white', width: '22px', height: '22px', padding: '0', lineHeight: '20px', fontSize: '19px', cursor: 'pointer'}});
                            close.addEventListener('click', evt => {{ evt.stopPropagation(); menu.remove(); }});
                            closeRow.appendChild(close);
                            panel.prepend(closeRow);
                            item.addEventListener('mouseenter', () => {{ panel.style.display = 'block'; prepare(); }});
                            item.addEventListener('mouseleave', () => {{ if (panel.dataset.pinned !== '1') panel.style.display = 'none'; }});
                            item.addEventListener('click', evt => {{
                                if (panel.contains(evt.target)) return;
                                evt.stopPropagation();
                                menu.querySelectorAll('.protein-context-panel').forEach(other => {{
                                    other.dataset.pinned = '0';
                                    other.style.display = 'none';
                                    other.firstChild.style.display = 'none';
                                }});
                                panel.dataset.pinned = '1';
                                menu.dataset.pinned = '1';
                                closeRow.style.display = 'block';
                                panel.style.display = 'block';
                                prepare();
                            }});
                            return closeRow;
                        }};
                        bindProteinSubmenu(liProtein, submenu);
                        ul.appendChild(liProtein);
                        const liPTMs = document.createElement('li');
                        liPTMs.textContent = 'PTMs';
                        liPTMs.style.padding = '4px 8px';
                        liPTMs.style.cursor = 'pointer';
                        liPTMs.style.position = 'relative';
                        const ptmSubmenu = document.createElement('ul');
                        ptmSubmenu.style.position = 'absolute';
                        ptmSubmenu.style.left = '100%';
                        ptmSubmenu.style.top = '0';
                        ptmSubmenu.style.backgroundColor = 'white';
                        ptmSubmenu.style.border = '1px solid #ccc';
                        ptmSubmenu.style.padding = '0';
                        ptmSubmenu.style.margin = '0';
                        ptmSubmenu.style.display = 'none';
                        ptmSubmenu.style.listStyle = 'none';
                        const uniprot = currentSelected[id];
                        const ptmDataOwner = String(pb?.selected_uniprot || pb?.proteins?.[0] || '');
                        const hasProtboxPtmData = Object.prototype.hasOwnProperty.call(pb || {{}}, 'ptm_data') &&
                            ptmDataOwner === String(uniprot) && pb.ptm_data && typeof pb.ptm_data === 'object';
                        const ptms = hasProtboxPtmData ? pb.ptm_data : (proteinData[uniprot]?.PTMs || {{}});
                        const overrideMapForMenu = pb?.ptm_overrides?.[uniprot] || {{}};
                        const ptmEntries = Object.entries(ptms);
                        const ptmLoading = document.createElement('li');
                        ptmLoading.textContent = ptmEntries.length ? 'Loading PTMs...' : 'No PTMs available';
                        ptmLoading.style.padding = '4px 8px';
                        ptmLoading.style.color = '#666';
                        ptmSubmenu.appendChild(ptmLoading);
                        const ensurePtmSubmenu = () => {{
                            if (ptmSubmenu.dataset.loaded === '1' || ptmSubmenu.dataset.loading === '1') return;
                            ptmSubmenu.dataset.loading = '1';
                            const batchSize = 80;
                            const buildItem = (ptm_key, ptm) => {{
                                const subLi = document.createElement('li');
                                subLi.style.padding = '4px 8px';
                                subLi.style.cursor = 'pointer';
                                subLi.style.display = 'flex';
                                subLi.style.alignItems = 'center';
                                subLi.style.gap = '8px';
                                const ptmPreview = document.createElement('span');
                                ptmPreview.style.display = 'inline-flex';
                                ptmPreview.style.alignItems = 'center';
                                ptmPreview.style.justifyContent = 'center';
                                ptmPreview.style.width = '18px';
                                ptmPreview.style.height = '18px';
                                ptmPreview.style.position = 'relative';
                                const ptmShape = ptm && typeof ptm.shape === 'string' ? ptm.shape.toLowerCase() : 'circle';
                                ptmPreview.style.fontSize = '10px';
                                ptmPreview.style.fontWeight = 'bold';
                                ptmPreview.style.color = '#000';
                                ptmPreview.style.lineHeight = '1';
                                ptmPreview.style.flexShrink = '0';
                                const ptmPreviewShape = document.createElement('span');
                                ptmPreviewShape.style.position = 'absolute';
                                ptmPreviewShape.style.width = ptmShape === 'diamond' ? '12px' : '16px';
                                ptmPreviewShape.style.height = ptmShape === 'diamond' ? '12px' : '16px';
                                ptmPreviewShape.style.border = '1px solid #222';
                                ptmPreviewShape.style.borderRadius = ptmShape === 'circle' ? '50%' : '0';
                                if (ptmShape === 'diamond') ptmPreviewShape.style.transform = 'rotate(45deg)';
                                try {{
                                    ptmPreviewShape.style.backgroundColor = entityColor(ptm) || '#ccc';
                                }} catch (err) {{
                                    ptmPreviewShape.style.backgroundColor = '#ccc';
                                }}
                                const ptmPreviewSymbol = document.createElement('span');
                                ptmPreviewSymbol.style.position = 'relative';
                                ptmPreviewSymbol.textContent = ptm.symbol || '';
                                ptmPreview.appendChild(ptmPreviewShape);
                                ptmPreview.appendChild(ptmPreviewSymbol);
                                const ptmLabel = document.createElement('span');
                                ptmLabel.textContent = ptm.label || ptm_key;
                                subLi.dataset.observationId = ptm.observation_id || ptm_key;
                                subLi.dataset.datasetId = ptm.dataset_id || '';
                                subLi.appendChild(ptmPreview);
                                subLi.appendChild(ptmLabel);
                                const override = overrideMapForMenu[ptm_key] || null;
                                const isHidden = override?.hidden === true;
                                const hasCoords = toFiniteNumber(ptm.shape_x) !== null && toFiniteNumber(ptm.shape_y) !== null;
                                const isSpawned = !!draw.findOne(`[data-id="${{ptmElementId(id, uniprot, ptm_key, 'shape')}}"]`) && !isHidden;
                                if (isSpawned) {{
                                    subLi.style.backgroundColor = 'grey';
                                    subLi.style.cursor = 'not-allowed';
                                }} else {{
                                    subLi.style.backgroundColor = 'white';
                                    subLi.addEventListener('click', (event) => {{
                                        event.stopPropagation();
                                        if (subLi.dataset.spawned === '1') return;
                                        if (spawnPtmForProtbox(id, uniprot, ptm_key, {{
                                            spawnInCenter: false,
                                            resetLabelPosition: true
                                        }})) {{
                                            if (ptmSubmenu.dataset.pinned === '1') {{
                                                subLi.style.backgroundColor = 'grey';
                                                subLi.style.cursor = 'not-allowed';
                                                subLi.dataset.spawned = '1';
                                            }} else menu.remove();
                                        }} else {{
                                            ptmLabel.textContent = (ptm.label || ptm_key) + ' · No free PTM slot';
                                        }}
                                    }});
                                }}
                                return subLi;
                            }};
                            const pump = (startIdx) => {{
                                if (startIdx === 0) {{
                                    Array.from(ptmSubmenu.children).forEach(child => {{ if (child !== ptmCloseRow) child.remove(); }});
                                }}
                                const frag = document.createDocumentFragment();
                                const endIdx = Math.min(startIdx + batchSize, ptmEntries.length);
                                for (let idx = startIdx; idx < endIdx; idx++) {{
                                    const [ptm_key, ptm] = ptmEntries[idx];
                                    frag.appendChild(buildItem(ptm_key, ptm));
                                }}
                                ptmSubmenu.appendChild(frag);
                                if (endIdx < ptmEntries.length) {{
                                    window.requestAnimationFrame(() => pump(endIdx));
                                }} else {{
                                    ptmSubmenu.dataset.loading = '0';
                                    ptmSubmenu.dataset.loaded = '1';
                                }}
                            }};
                            window.requestAnimationFrame(() => pump(0));
                        }};
                        liPTMs.appendChild(ptmSubmenu);
                        const ptmCloseRow = bindProteinSubmenu(liPTMs, ptmSubmenu, ensurePtmSubmenu);
                        ul.appendChild(liPTMs);
                        const liLinks = document.createElement('li');
                        liLinks.textContent = 'Links';
                        liLinks.style.padding = '4px 8px';
                        liLinks.style.cursor = 'pointer';
                        liLinks.style.position = 'relative';
                        const linksSubmenu = document.createElement('ul');
                        linksSubmenu.style.position = 'absolute';
                        linksSubmenu.style.left = '100%';
                        linksSubmenu.style.top = '0';
                        linksSubmenu.style.backgroundColor = 'white';
                        linksSubmenu.style.border = '1px solid #ccc';
                        linksSubmenu.style.padding = '0';
                        linksSubmenu.style.margin = '0';
                        linksSubmenu.style.display = 'none';
                        linksSubmenu.style.listStyle = 'none';
                        const createLinkMenuItem = (label, urlBuilder) => {{
                            const linkLi = document.createElement('li');
                            linkLi.textContent = label;
                            linkLi.style.padding = '4px 8px';
                            linkLi.style.cursor = 'pointer';
                            linkLi.addEventListener('click', () => {{
                                const uniprot = currentSelected[id];
                                if (uniprot) {{
                                    const safeId = encodeURIComponent(uniprot);
                                    window.open(urlBuilder(safeId), '_blank');
                                }}
                                menu.remove();
                            }});
                            return linkLi;
                        }};
                        linksSubmenu.appendChild(createLinkMenuItem('UniProt', safeId => `https://www.uniprot.org/uniprotkb/${{safeId}}/entry`));
                        linksSubmenu.appendChild(createLinkMenuItem('PSP', safeId => `https://www.phosphosite.org/uniprotAccAction?id=${{safeId}}`));
                        liLinks.appendChild(linksSubmenu);
                        bindProteinSubmenu(liLinks, linksSubmenu);
                        ul.appendChild(liLinks);
                        menu.appendChild(ul);
                        container.appendChild(menu);
                        const removeMenu = (event) => {{
                            if (menu.isConnected && (menu.contains(event.target) || menu.dataset.pinned === '1')) return;
                            if (menu.parentNode) menu.remove();
                            document.removeEventListener('click', removeMenu);
                        }};
                        document.addEventListener('click', removeMenu);
                    }});
                }} catch (e) {{ }}
            }};
            function restoreProtboxSnapshot(snapshot, insertIndex = protBoxes.length) {{
                if (!snapshot) return null;
                const clone = cloneData(snapshot);
                if (!clone) return null;
                const safeIndex = Math.max(0, Math.min(insertIndex, protBoxes.length));
                protBoxes.splice(safeIndex, 0, clone);
                const numericId = Number(clone.protbox_id);
                if (Number.isFinite(numericId)) {{
                    protboxCounter = Math.max(protboxCounter, numericId);
                }}
                renderProtbox(clone, safeIndex);
                registerProtboxBaseGeometry(clone);
                return clone;
            }}
            const registerProtboxBaseGeometry = (pb) => {{
                if (!pb) return;
                const id = pb.protbox_id || `unknown_${{protBoxes.indexOf(pb)}}`;
                if (!id) return;
                const width = pb.width || 46;
                const height = pb.height || 17;
                protboxMap[id] = {{ x: pb.x || 0, y: pb.y || 0, width, height }};
                const spacing = settings.ptm_circle_spacing || 4;
                const pbX = pb.x || 0;
                const pbY = pb.y || 0;
                protboxSnapPoints[id] = {{
                    'N1': {{ x: pbX + width * 0.2, y: pbY - spacing }},
                    'N2': {{ x: pbX + width * 0.5, y: pbY - spacing }},
                    'N3': {{ x: pbX + width * 0.8, y: pbY - spacing }},
                    'S1': {{ x: pbX + width * 0.2, y: pbY + height + spacing }},
                    'S2': {{ x: pbX + width * 0.5, y: pbY + height + spacing }},
                    'S3': {{ x: pbX + width * 0.8, y: pbY + height + spacing }},
                    'W1': {{ x: pbX - spacing, y: pbY + height * 0.33 - 2 }},
                    'W2': {{ x: pbX - spacing, y: pbY + height * 0.66 + 2 }},
                    'E1': {{ x: pbX + width + spacing, y: pbY + height * 0.33 - 2 }},
                    'E2': {{ x: pbX + width + spacing, y: pbY + height * 0.66 + 2 }},
                }};
            }};
            protBoxes.forEach((pb, index) => {{
                renderProtbox(pb, index);
                registerProtboxBaseGeometry(pb);
            }});
            ptmTagObstacles = null;
            watchPtmTagIcons();
            const refreshPtmOverflowIndicators = () => {{
                for (const entry of ptmOverflowEntries) {{
                    const shown = entry.keys.filter((key) => {{
                        const shape = draw.findOne(`[data-id="${{ptmElementId(entry.protboxId, entry.uniprot, key, 'shape')}}"]`);
                        return shape && shape.node && shape.node.getAttribute('display') !== 'none' && shape.node.style.display !== 'none';
                    }}).length;
                    entry.marker.node.style.display = entry.keys.length > shown && overlayState.protboxes !== false ? '' : 'none';
                }}
            }};
            container.__mkRefreshPtmOverflowIndicators = refreshPtmOverflowIndicators;
            container.__mkPtmOverflowObserver = new MutationObserver((records) => {{
                if (records.some((record) => record.addedNodes.length || record.removedNodes.length)) refreshPtmOverflowIndicators();
            }});
            container.__mkPtmOverflowObserver.observe(protboxGroup.node, {{ childList: true, subtree: true }});
            refreshPtmOverflowIndicators();
            const autoSpawnPtmsForProtbox = (pb) => {{
                if (!pb || !pb.protbox_id) return;
                const proteins = Array.isArray(pb.proteins) ? pb.proteins : [];
                // Only spawn PTMs for the protein currently shown in the protbox
                const selectedUni = pb.selected_uniprot || proteins[0];
                if (!selectedUni) return;
                const maxPtm = Number(settings.ptm_max_display || 0);
                const snapOrder = ptmPositionPriority;
                const prot = proteinData && proteinData[selectedUni];
                // Kinase-substrate views can show the same accession in two
                // roles, with different PTM sets on each protbox. Keep auto
                // spawning on the per-protbox list used by renderProtbox;
                // the accession-wide catalog may also contain kinase PTMs
                // that are not substrate sites for this relationship.
                const ptmDataOwner = String(pb.selected_uniprot || proteins[0] || '');
                const hasProtboxPtmData = Object.prototype.hasOwnProperty.call(pb, 'ptm_data') &&
                    ptmDataOwner === String(selectedUni) && pb.ptm_data && typeof pb.ptm_data === 'object';
                const ptms = hasProtboxPtmData ? pb.ptm_data : (prot && prot.PTMs);
                if (!ptms || typeof ptms !== 'object') return;
                const entries = Object.entries(ptms);
                if (!entries.length) return;
                const explicitSelection = pb.explicit_ptm_selection === true;
                const requestedKeys = Array.isArray(pb.requested_ptm_keys)
                    ? new Set(pb.requested_ptm_keys.map((key) => String(key)))
                    : new Set();
                const spawnEntries = explicitSelection
                    ? entries.filter(([ptmKey]) => requestedKeys.has(String(ptmKey)))
                    : entries.slice(0, maxPtm > 0 ? Math.min(maxPtm, entries.length) : entries.length);
                let idx = 0;
                for (const [ptmKey] of spawnEntries) {{
                    const override = getPtmOverride(pb.protbox_id, selectedUni, ptmKey);
                    // An explicit empty placement came from the layout pass.
                    // Only user-requested sites may override that decision.
                    if (override?.hidden === true || (!explicitSelection && override?.shape_x === null && override?.shape_y === null)) continue;
                    const shapeId = ptmElementId(pb.protbox_id, selectedUni, ptmKey, 'shape');
                    if (draw.find(`[data-id="${{shapeId}}"]`).length) {{
                        continue;
                    }}
                    const posKey = snapOrder[idx % snapOrder.length];
                    idx += 1;
                    spawnPtmForProtbox(pb.protbox_id, selectedUni, ptmKey, {{
                        preferredSnapKey: posKey,
                        spawnInCenter: false,
                        recordHistory: false
                    }});
                }}
            }};
            protBoxes.forEach(autoSpawnPtmsForProtbox);
            badgeSlotGuardActive = false; // loading is done: later placements may use W1 again
            const ensureCompoundClientId = (compound, fallbackIndex = 0) => {{
                if (!compound) return null;
                if (compound._client_id) {{
                    registerCompoundAutoId(compound._client_id);
                    return compound._client_id;
                }}
                if (compound.compound_id !== undefined && compound.compound_id !== null) {{
                    compound._client_id = `compound_${{compound.compound_id}}`;
                    return compound._client_id;
                }}
                const generated = `compound_auto_${{++compoundAutoCounter}}`;
                compound._client_id = generated;
                registerCompoundAutoId(generated);
                return compound._client_id;
            }};
            const renderCompound = (compound, index = 0, options = {{}}) => {{
                if (!compound) return null;
                const id = ensureCompoundClientId(compound, index);
                const x = compound.x || 0;
                const y = compound.y || 0;
                const w = compound.width || 14;
                const h = compound.height || 14;
                const r = Math.max(w, h) / 2;
                // Older saved layouts may still say 'rectangle': draw those as pills too.
                const wikiShapeRaw = compound.original_wiki_shape === 'rectangle' ? 'roundedrectangle' : compound.original_wiki_shape;
                const wikiShape = wikiCompoundShapes.has(wikiShapeRaw) ? wikiShapeRaw : '';
                const label = wikiShape ? (compound.label || '') : (compound.label || (compound.kegg_compound || '').replace(/^cpd:/, '') || 'C?');
                const compoundComparisonIndices = measuredTemporalIndices(compound, 'compound');
                const compoundColorIndex = temporalModeEnabled() && compoundComparisonIndices.length === 1 ? compoundComparisonIndices[0] : activeFcIndex;
                const stroke = wikiShape === 'none' ? 'none' : compound[`outline_color_${{compoundColorIndex}}`] !== undefined
                    ? entityOutlineColor(compound, compoundColorIndex) : (compound.border_color || 'black');
                const metaboliteDatasetLoaded = !!pickSettingValue('metabolite_file_path', '');
                const hasCompoundFc = parseFoldChange(compound, compoundColorIndex) !== null
                    || compound[`fc_color_${{compoundColorIndex}}`] !== undefined
                    || compound[`fold_change_${{compoundColorIndex}}`] !== undefined;
                const fill = hasCompoundFc
                    ? entityColor(compound, compoundColorIndex)
                    : (wikiShape === 'none' ? 'transparent' : (metaboliteDatasetLoaded ? '#808080' : (compound.bgcolor || '#FFFFFF')));
                // Threshold label colors apply only to WikiPathways labels drawn inside a visible node.
                const ruleTextColor = wikiShape && wikiShape !== 'none' && hasCompoundFc
                    ? labelRuleColor(compound, 'metabolite', compoundColorIndex) : null;
                const textColor = ruleTextColor || compound.fgcolor || '#000000';
                const tooltipText = compound.tooltip || '';
                const tooltipHtml = compound.tooltip_html || '';
                const g = compoundGroup.group().attr({{
                    'data-id': id,
                    'data-type': 'compound',
                    'data-tooltip': tooltipText,
                    'data-tooltip-html': tooltipHtml
                }});
                const makeBody = () => {{
                    if (!wikiShape) return g.circle(r * 2).cx(x).cy(y);
                    const tag = wikiShape === 'oval' ? 'ellipse' : (wikiCompoundPolygons[wikiShape] ? 'polygon' : 'rect');
                    const body = SVG.adopt(document.createElementNS(compoundSvgNs, tag)).addTo(g);
                    body.attr({{'data-base-width':w, 'data-base-height':h}});
                    setWikiCompoundGeometry(body.node, wikiShape, x, y, w, h);
                    return body;
                }};
                const body = makeBody().fill(fill).stroke({{ color: stroke, width: 1 }});
                if (wikiShape) body.attr('data-wiki-compound-shape', wikiShape);
                const compoundSegments = temporalModeEnabled() ? compoundComparisonIndices.length : 1;
                if (hasCompoundFc && compoundSegments > 1) {{
                    body.fill('transparent').stroke({{ color: 'none', width: 0 }});
                    const defs = document.createElementNS(compoundSvgNs, 'defs');
                    g.node.appendChild(defs);
                    for (let segmentIndex = 1; segmentIndex <= compoundSegments; segmentIndex += 1) {{
                        const originalIdx = compoundComparisonIndices[segmentIndex - 1];
                        const clipId = `mk-compound-${{String(id).replace(/[^a-zA-Z0-9_-]/g, '_')}}-${{segmentIndex}}-${{Math.random().toString(36).slice(2)}}`;
                        const clip = document.createElementNS(compoundSvgNs, 'clipPath');
                        clip.setAttribute('id', clipId);
                        const slice = document.createElementNS(compoundSvgNs, 'rect');
                        slice.setAttribute('data-role', 'compound-comparison-clip');
                        setCompoundComparisonClip(slice, x, y, wikiShape ? w : 2 * r, wikiShape ? h : 2 * r, segmentIndex - 1, compoundSegments);
                        clip.appendChild(slice);
                        defs.appendChild(clip);
                        makeBody().fill(entityColor(compound, originalIdx))
                            .stroke({{ color: wikiShape === 'none' ? 'none' : entityOutlineColor(compound, originalIdx), width: 1 }})
                            .attr({{ 'clip-path': `url(#${{clipId}})`, 'pointer-events': 'none',
                                     'data-role': 'compound-segment', 'data-comparison-index': originalIdx }});
                    }}
                    body.attr('data-comparison-segments', compoundSegments).front();
                }}
                body.attr({{
                    'data-role': 'compound-shape',
                    'data-original-stroke': stroke,
                    'data-original-stroke-width': 1,
                    'data-tooltip': tooltipText,
                    'data-tooltip-html': tooltipHtml
                }});
                g.node.addEventListener('mouseenter', e => {{
                    const htmlTip = g.attr('data-tooltip-html') || '';
                    const tip = htmlTip || g.attr('data-tooltip') || '';
                    if (hoverTooltipsAllowed() && tip) {{
                        scheduleTooltipShow(tip, Boolean(htmlTip), e);
                    }}
                }});
                g.node.addEventListener('mousemove', e => {{
                    if (hoverTooltipsAllowed()) moveTooltipFromEvent(e);
                }});
                g.node.addEventListener('mouseleave', () => {{ hideTooltipNow(); }});
                const labelOffset = settings.compound_label_offset || 6;
                const t = g.text(wikiShape ? '' : label)
                    .font({{
                        size: (wikiShape && compound.label_size) || settings.compound_label_size || 10,
                        family: (wikiShape && compound.label_font) || settings.compound_label_font || 'Arial',
                        anchor: 'middle',
                        leading: '1.2em'
                    }})
                    .fill(textColor);
                if (wikiShape) {{
                    const lines = label.split(/\\r?\\n/);
                    // Lift the first line so a multi-line block is centred on the node (1.2em line spacing).
                    const labelFontSize = Number(t.attr('font-size')) || 10;
                    t.attr({{x, y: y - 0.6 * (lines.length - 1) * labelFontSize, 'dominant-baseline':'central'}});
                    if (lines.length === 1) t.plain(label);
                    // Build every line in one pass (a bare tspan() call clears the earlier lines) and mark
                    // them as SVG.js new lines so they follow the text's x when the node is dragged.
                    else t.text(add => lines.forEach(line => add.tspan(line).newLine()));
                }} else {{
                    t.center(x, y + r + labelOffset);
                }}
                t.attr({{
                    'data-id': `${{id}}_label`,
                    'data-type': 'compound-label',
                    'pointer-events': 'none',
                    'data-original-fill': textColor
                }});
                if (overlayState.compounds === false || overlayState.compoundLabels === false) t.hide();
                makeDraggable(g, 'compound', id);
                if (mkHistory && options.recordHistory) {{
                    const snapshot = cloneData(compound);
                    if (snapshot) {{
                        const entry = {{
                            kind: 'compound-add',
                            snapshot,
                            index
                        }};
                        entry.handlers = {{
                            undo: () => mkHistory.runWithoutRecording(() => {{
                                deleteCompoundById(snapshot._client_id, {{ suppressHistory: true }});
                            }}),
                            redo: () => mkHistory.runWithoutRecording(() => {{
                                restoreCompoundSnapshot(snapshot, entry.index);
                            }})
                        }};
                        mkHistory.recordAction(entry);
                    }}
                }}
                return g;
            }};
            const restoreCompoundSnapshot = (snapshot, insertIndex = compounds.length) => {{
                if (!snapshot) return null;
                const clone = cloneData(snapshot);
                if (!clone) return null;
                const safeIndex = Math.max(0, Math.min(insertIndex, compounds.length));
                ensureCompoundClientId(clone, safeIndex);
                compounds.splice(safeIndex, 0, clone);
                renderCompound(clone, safeIndex, {{ recordHistory: false }});
                return clone;
            }};
            const ensureTextClientId = (textBlock, fallbackIndex = 0) => {{
                if (!textBlock) return null;
                if (textBlock._client_id) {{
                    registerTextAutoId(textBlock._client_id);
                    return textBlock._client_id;
                }}
                if (textBlock.text_id !== undefined && textBlock.text_id !== null) {{
                    textBlock._client_id = `text_${{textBlock.text_id}}`;
                    return textBlock._client_id;
                }}
                const generated = `text_auto_${{++textAutoCounter}}`;
                textBlock._client_id = generated;
                registerTextAutoId(generated);
                return textBlock._client_id;
            }};
            const renderTextBox = (textBlock, index = 0, options = {{}}) => {{
                if (!textBlock) return null;
                const id = ensureTextClientId(textBlock, index);
                textBlock.width = toCoordinateNumber(textBlock.width, 160);
                textBlock.height = toCoordinateNumber(textBlock.height, 80);
                textBlock.x = toCoordinateNumber(textBlock.x, 0);
                textBlock.y = toCoordinateNumber(textBlock.y, 0);
                textBlock.bgcolor = textBlock.bgcolor || 'transparent';
                textBlock.fgcolor = textBlock.fgcolor || '#000000';
                textBlock.border_color = textBlock.border_color || '#000000';
                textBlock.border_width = textBlock.border_width || 1;
                const style = resolveTextStyle(textBlock);
                textBlock.text_style = style;
                const isShape = !!textBlock.shape_type;
                const isBracket = String(textBlock.shape_type || '').toLowerCase() === 'bracket';
                const htmlContent = (textBlock.html !== undefined) ? textBlock.html : (textBlock.label || '');
                const parentGroup = isShape ? shapeGroup : textGroup;
                const g = parentGroup.group().attr({{ 'data-id': id, 'data-type': 'text-box' }});
                const buildBracketShapePath = (tb) => {{
                    const x = Number(tb.x || 0);
                    const y = Number(tb.y || 0);
                    const width = Number(tb.width || 0);
                    const height = Number(tb.height || 0);
                    return 'M ' + x.toFixed(3)
                        + ' ' + y.toFixed(3)
                        + ' L ' + (x + width).toFixed(3)
                        + ' ' + y.toFixed(3)
                        + ' L ' + (x + width).toFixed(3)
                        + ' ' + (y + height).toFixed(3)
                        + ' L ' + x.toFixed(3)
                        + ' ' + (y + height).toFixed(3);
                }};
                const hitRect = g.rect(textBlock.width + TEXT_HIT_PADDING * 2, textBlock.height + TEXT_HIT_PADDING * 2)
                    .move(textBlock.x - TEXT_HIT_PADDING, textBlock.y - TEXT_HIT_PADDING)
                    .fill({{ color: '#000', opacity: 0.001 }})
                    .stroke({{ width: 0, color: 'transparent' }});
                hitRect.back().attr({{ 'data-role': 'text-hit' }});
                hitRect.node.style.pointerEvents = 'all';
                hitRect.back();
                const isTransparentShape = isShape && (!textBlock.bgcolor || textBlock.bgcolor === 'transparent' || textBlock.bgcolor === 'none');
                const outlineRadius = (() => {{
                    if (textBlock.shape_type === 'rounded') return 12;
                    if (textBlock.shape_type === 'circle') return Math.max(textBlock.width, textBlock.height) / 2;
                    return 4;
                }})();
                const outlineRect = isBracket
                    ? g.path(buildBracketShapePath(textBlock))
                        .fill('none')
                        .stroke({{ color: textBlock.border_color, width: textBlock.border_width || 1, linecap: 'round', linejoin: 'round' }})
                        .attr({{ 'data-role': 'text-outline', 'data-original-stroke': textBlock.border_color || 'black', 'data-original-stroke-width': textBlock.border_width || 1 }})
                    : g.rect(textBlock.width, textBlock.height)
                        .move(textBlock.x, textBlock.y)
                        .fill('transparent')
                        .stroke({{ color: textBlock.border_color, width: textBlock.border_width || 1 }})
                        .radius(outlineRadius)
                        .attr({{ 'data-role': 'text-outline', 'data-original-stroke': textBlock.border_color || 'black', 'data-original-stroke-width': textBlock.border_width || 1 }});
                const rectRadius = outlineRadius;
                const rect = isBracket
                    ? g.path(buildBracketShapePath(textBlock)).fill('none').stroke({{ color: 'transparent', width: 0 }})
                    : g.rect(textBlock.width, textBlock.height).move(textBlock.x, textBlock.y).fill(textBlock.bgcolor).stroke({{ color: 'transparent', width: 0 }}).radius(rectRadius);
                rect.attr({{
                    'data-role': 'text-rect',
                    'data-original-stroke': textBlock.border_color || 'black',
                    'data-original-stroke-width': textBlock.border_width || 1
                }});
                const foreign = g.foreignObject(textBlock.width, textBlock.height).move(textBlock.x, textBlock.y).attr({{ 'data-role': 'text-fo' }});
                const editor = document.createElement('div');
                editor.className = 'mk-text-editor';
                editor.setAttribute('data-text-id', id);
                editor.style.background = isShape ? 'transparent' : textBlock.bgcolor;
                editor.innerHTML = isShape ? '' : sanitizeEditorHtml(htmlContent || '');
                applyStyleToEditor(editor, style);
                editor.contentEditable = false;
                if (isTransparentShape) {{
                    hitRect.node.style.pointerEvents = 'none';
                    rect.node.style.pointerEvents = 'none';
                    foreign.node.style.pointerEvents = 'none';
                }}
                if (isShape) {{
                    editor.style.display = 'none';
                    foreign.node.style.display = 'none';
                    // Render shape label directly on SVG if provided
                    if (textBlock.label) {{
                        const alignMap = {{ left: 'start', center: 'middle', right: 'end' }};
                        const verticalMap = {{ top: 'top', center: 'middle', bottom: 'bottom' }};
                        const styleAlign = (textBlock.text_style && textBlock.text_style.align) ? textBlock.text_style.align.toLowerCase() : 'center';
                        const styleVertical = (textBlock.text_style && textBlock.text_style.vertical) ? textBlock.text_style.vertical.toLowerCase() : 'center';
                        const anchor = alignMap[styleAlign] || 'middle';
                        let tx = textBlock.x + textBlock.width / 2;
                        if (anchor === 'start') tx = textBlock.x + 4;
                        if (anchor === 'end') tx = textBlock.x + textBlock.width - 4;
                        const fontSize = textBlock.text_style?.fontSize || 12;
                        let ty = textBlock.y + textBlock.height / 2;
                        if (styleVertical === 'top') ty = textBlock.y + fontSize / 2 + 2;
                        if (styleVertical === 'bottom') ty = textBlock.y + textBlock.height - fontSize / 2 - 2;
                        const lbl = g.text(textBlock.label)
                            .font({{
                                size: fontSize,
                                family: textBlock.text_style?.fontFamily || baseTextStyle().fontFamily,
                                anchor,
                                weight: textBlock.text_style?.bold ? 'bold' : 'normal',
                                style: textBlock.text_style?.italic ? 'italic' : 'normal',
                                leading: '1.2em'
                            }})
                            .fill(textBlock.fgcolor || '#000000');
                        lbl.center(tx, ty);
                        lbl.attr({{ 'data-role': 'shape-label', 'pointer-events': 'all' }});
                        // Allow independent dragging of the shape label
                        makeDraggable(lbl, 'shape-label', `${{id}}_shape_label`, id);
                    }}
                }}
                textBlock.label = editor.textContent || textBlock.label || '';
                foreign.node.appendChild(editor);
                const focusEditor = (selectAll = false) => {{
                    selectElement(g, 'text-box', id);
                    enterTextEditMode(id, {{ selectAll }});
                }};
                if (!isShape) {{
                    editor.addEventListener('mousedown', evt => {{
                        selectTextBox(evt);
                    }});
                    editor.addEventListener('dblclick', evt => {{
                        evt.stopPropagation();
                        focusEditor(true);
                    }});
                    editor.addEventListener('contextmenu', evt => {{
                        selectTextBox(evt);
                        const sel = window.getSelection();
                        const hasSelection = selectionInsideEditor(editor) && sel && sel.rangeCount > 0 && !sel.isCollapsed;
                        if (selectionMap.size > 1) {{
                            evt.preventDefault();
                            evt.stopPropagation();
                            showGroupingMenu(evt, {{ mode: 'create' }});
                            return;
                        }}
                        if (hasSelection) {{
                            showTextFormatMenu(evt, id, editor);
                        }} else {{
                            showTextBoxMenu(evt, id, editor, isShape);
                        }}
                    }});
                    g.node.addEventListener('dblclick', () => focusEditor(true));
                    rect.node.addEventListener('dblclick', () => focusEditor(true));
                }}
                const selectTextBox = (evt = null) => {{
                    const additive = !!(evt && ((evt.ctrlKey || evt.metaKey) || evt.button === 2));
                    const toggle = !!(evt && (evt.ctrlKey || evt.metaKey));
                    selectElement(g, 'text-box', id, null, {{ additive, toggle }});
                }};
                const showHandles = () => {{
                    ensureTextHandles(id, textBlock);
                    toggleTextHandles(id, true);
                }};
                rect.on('mousedown', e => {{
                    if (isTextEditing && activeTextEditorId === id) return;
                    selectTextBox(e);
                    showHandles();
                }});
                outlineRect.on('mousedown', e => {{
                    if (isTextEditing && activeTextEditorId === id) return;
                    selectTextBox(e);
                    showHandles();
                }});
                foreign.on('mousedown', e => {{
                    if (isTextEditing && activeTextEditorId === id) return;
                    selectTextBox(e);
                    showHandles();
                }});
                hitRect.on('mousedown', e => {{
                    if (isTextEditing && activeTextEditorId === id) return;
                    selectTextBox(e);
                    showHandles();
                }});
                const maybeShowGroupMenu = (evt) => {{
                    const key = selectionKey('text-box', id);
                    if (selectionMap.has(key) && selectionMap.size > 1) {{
                        evt.preventDefault();
                        evt.stopPropagation();
                        showGroupingMenu(evt, {{ mode: 'create' }});
                        return true;
                    }}
                    return false;
                }};
                rect.node.addEventListener('contextmenu', e => {{
                    selectTextBox(e);
                    if (!maybeShowGroupMenu(e)) {{
                        showTextBoxMenu(e, id, editor, isShape);
                    }}
                }});
                outlineRect.node.addEventListener('contextmenu', e => {{
                    selectTextBox(e);
                    if (!maybeShowGroupMenu(e)) {{
                        showTextBoxMenu(e, id, editor, isShape);
                    }}
                }});
                hitRect.node.addEventListener('contextmenu', e => {{
                    selectTextBox(e);
                    if (!maybeShowGroupMenu(e)) {{
                        showTextBoxMenu(e, id, editor, isShape);
                    }}
                }});
                if (!isTransparentShape && !(isShape && textBlock.is_background)) {{
                    makeDraggable(hitRect, 'text-box', id);
                    makeDraggable(rect, 'text-box', id);
                    makeDraggable(foreign, 'text-box', id);
                }}
                if (!(isShape && textBlock.is_background)) {{
                    makeDraggable(g, 'text-box', id);
                    makeDraggable(outlineRect, 'text-box', id);
                }} else {{
                    hitRect.node.style.pointerEvents = 'none';
                    rect.node.style.pointerEvents = 'none';
                    foreign.node.style.pointerEvents = 'none';
                    outlineRect.node.style.pointerEvents = 'none';
                }}
                ensureTextHandles(id, textBlock);
                toggleTextHandles(id, false);
                if (options.startEditing) {{
                    setTimeout(() => focusEditor(true), 0);
                }}
                if (mkHistory && options.recordHistory) {{
                    const snapshot = cloneData(textBlock);
                    if (snapshot) {{
                        const entry = {{
                            kind: 'text-add',
                            snapshot,
                            index
                        }};
                        entry.handlers = {{
                            undo: () => mkHistory.runWithoutRecording(() => {{
                                deleteTextBoxById(snapshot._client_id, {{ suppressHistory: true }});
                            }}),
                            redo: () => mkHistory.runWithoutRecording(() => {{
                                restoreTextSnapshot(snapshot, entry.index);
                            }})
                        }};
                        mkHistory.recordAction(entry);
                    }}
                }}
                return g;
            }};
            const restoreTextSnapshot = (snapshot, insertIndex = textBlocks.length) => {{
                if (!snapshot) return null;
                const clone = cloneData(snapshot);
                if (!clone) return null;
                const safeIndex = Math.max(0, Math.min(insertIndex, textBlocks.length));
                ensureTextClientId(clone, safeIndex);
                textBlocks.splice(safeIndex, 0, clone);
                renderTextBox(clone, safeIndex, {{ recordHistory: false }});
                return clone;
            }};
            const createLegendCard = (svgX = 0, svgY = 0) => {{
                const card = window.mkLegendMenu?.legendCard(currentLegendContext(), {{}});
                if (!card) return null;
                const id = `figure_key_${{++figureKeyCounter}}`;
                const g = legendCardLayer.group().attr({{ 'data-id': id, 'data-type': 'figure-key', 'data-legend-card': '1', 'data-legend-columns': card.columns, 'data-legend-scale': 1, 'data-legend-overrides': '{{}}' }});
                const image = g.image(legendCardHref(card.markup)).size(card.width, card.height)
                    .move(svgX - card.width / 2, svgY - card.height / 2);
                makeDraggable(g, 'figure-key', id);
                addLegendCardHandles(g, image);
                elementGroups[id] = [{{ element: g, offsetX: 0, offsetY: 0 }}];
                return g;
            }};
            const createFigureKey = (orientation = 'vertical', svgX = 0, svgY = 0) => {{
                let legendSource = 'fill';
                let legendLabels = {{}};
                let legendTemplateId = '';
                if (orientation && typeof orientation === 'object') {{
                    const spec = orientation;
                    legendSource = spec.source === 'outline' ? 'outline' : 'fill';
                    legendLabels = spec.labels || {{}};
                    legendTemplateId = String(spec.templateId || '');
                    if (spec.templateId) {{
                        const markup = window.mkLegendMenu?.render(spec.templateId, spec.labels || {{}},
                            {{gradientStops: gradientConfig.stops, outlineStops: gradientConfig.outlineStops}}, legendSource);
                        if (!markup) return null;
                        const parsed = new DOMParser().parseFromString(markup, 'image/svg+xml');
                        const box = String(parsed.documentElement.getAttribute('viewBox') || '0 0 160 50').split(/\\s+/).map(Number);
                        const width = Math.min(220, Math.max(90, Number(box[2]) || 160));
                        const height = width * ((Number(box[3]) || 50) / (Number(box[2]) || 160));
                        const id = `figure_key_${{++figureKeyCounter}}`;
                        const g = figureKeyGroup.group().attr({{ 'data-id': id, 'data-type': 'figure-key', 'data-legend-template': spec.templateId, 'data-legend-labels': JSON.stringify(spec.labels || {{}}), 'data-legend-source': legendSource }});
                        const image = g.image('data:image/svg+xml;charset=utf-8,' + encodeURIComponent(markup)).size(width, height).move(svgX - width / 2, svgY - height / 2);
                        makeDraggable(g, 'figure-key', id);
                        addLegendResizeHandle(g, image);
                        elementGroups[id] = [{{ element: g, offsetX: 0, offsetY: 0 }}];
                        return g;
                    }}
                    orientation = spec.orientation || 'vertical';
                }}
                const id = `figure_key_${{++figureKeyCounter}}`;
                const isHorizontal = orientation === 'horizontal';
                const width = isHorizontal ? 160 : 26;
                const height = isHorizontal ? 26 : 160;
                const sourceStops = legendSource === 'outline' ? gradientConfig.outlineStops : gradientConfig.stops;
                const stops = Array.isArray(sourceStops) && sourceStops.length >= 2
                    ? sourceStops
                    : [
                        {{ value: gradientConfig.maxNeg, color: gradientConfig.negColor }},
                        {{ value: 0, color: [255, 255, 255] }},
                        {{ value: gradientConfig.maxPos, color: gradientConfig.posColor }},
                    ];
                const minStopValue = Number(stops[0].value);
                const maxStopValue = Number(stops[stops.length - 1].value);
                const stopSpan = (maxStopValue - minStopValue) || 1;
                const grad = draw.gradient('linear');
                // Add native SVG stops explicitly: SVG.js' callback form can
                // serialize a vertical key with only the first stop's color.
                const stopNodes = stops.map((stop) => {{
                    const value = Number(stop.value);
                    const offsetRaw = (value - minStopValue) / stopSpan;
                    const offset = Math.max(0, Math.min(1, isHorizontal ? offsetRaw : (1 - offsetRaw)));
                    return {{offset, color: toRgbString(stop.color)}};
                }}).sort((a, b) => a.offset - b.offset);
                while (grad.node.firstChild) grad.node.removeChild(grad.node.firstChild);
                stopNodes.forEach((stop) => {{
                    const node = document.createElementNS('http://www.w3.org/2000/svg', 'stop');
                    node.setAttribute('offset', `${{(stop.offset * 100).toFixed(4)}}%`);
                    node.setAttribute('stop-color', stop.color);
                    node.setAttribute('stop-opacity', '1');
                    grad.node.appendChild(node);
                }});
                // Explicitly set the vector; vertical keys run top to bottom.
                grad.attr({{
                    gradientUnits: 'objectBoundingBox',
                    x1: '0%',
                    y1: '0%',
                    x2: isHorizontal ? '100%' : '0%',
                    y2: isHorizontal ? '0%' : '100%',
                }});
                const g = figureKeyGroup.group().attr({{ 'data-id': id, 'data-type': 'figure-key',
                    'data-legend-template': legendTemplateId, 'data-legend-labels': JSON.stringify(legendLabels),
                    'data-legend-source': legendSource }});
                const rect = g.rect(width, height).move(svgX, svgY).fill(grad).stroke({{ color: 'black', width: 1 }});
                rect.attr({{
                    'data-type': 'compound-shape',
                    'data-original-stroke': 'black',
                    'data-original-stroke-width': 1
                }});
                const fontSize = 11;
                if (isHorizontal) {{
                    const labelY = svgY + height + fontSize + 2;
                    stops.forEach((stop, idx) => {{
                        const value = Number(stop.value);
                        const offsetRaw = (value - minStopValue) / stopSpan;
                        const offset = Math.max(0, Math.min(1, offsetRaw));
                        const xPos = svgX + (offset * width);
                        const anchor = idx === 0 ? 'start' : (idx === (stops.length - 1) ? 'end' : 'middle');
                        const label = g.text(String(value)).font({{ size: fontSize, family: 'Arial', anchor }}).fill('#000');
                        label.attr({{ 'data-type': 'compound-label', 'data-original-fill': '#000' }});
                        label.move(anchor === 'middle' ? xPos : (anchor === 'start' ? xPos : xPos - 2), labelY);
                    }});
                }} else {{
                    const labelX = svgX + width + 6;
                    stops.forEach((stop) => {{
                        const value = Number(stop.value);
                        const offsetRaw = (value - minStopValue) / stopSpan;
                        const offset = Math.max(0, Math.min(1, 1 - offsetRaw));
                        const yPos = svgY + (offset * height) - (fontSize * 0.5);
                        const label = g.text(String(value)).font({{ size: fontSize, family: 'Arial', anchor: 'start' }}).fill('#000');
                        label.attr({{ 'data-type': 'compound-label', 'data-original-fill': '#000' }});
                        label.move(labelX, yPos);
                    }});
                }}
                g.text(String(legendLabels.caption_1 || '')).font({{size: 11, family: 'Arial', anchor: 'middle'}})
                    .fill('#000').attr({{x: svgX + width / 2, y: svgY - 7, 'data-legend-caption': 'caption_1'}});
                g.text(String(legendLabels.caption_2 || '')).font({{size: 11, family: 'Arial', anchor: 'middle'}})
                    .fill('#000').attr({{x: svgX + width / 2, y: svgY + height + (isHorizontal ? 32 : 16), 'data-legend-caption': 'caption_2'}});
                g.text(String(legendLabels.caption_3 || '')).font({{size: 11, family: 'Arial', anchor: 'middle'}})
                    .fill('#000').attr({{x: svgX + width / 2, y: svgY + height + (isHorizontal ? 48 : 32), 'data-legend-caption': 'caption_3'}});
                makeDraggable(g, 'figure-key', id);
                elementGroups[id] = [{{ element: g, offsetX: 0, offsetY: 0 }}];
                return g;
            }};
            const createProtboxAtPosition = (uniprot, svgX, svgY, options = {{}}) => {{
                const protein = ensureProteinRecord(uniprot);
                if (!protein) {{
                    console.warn('No protein data for', uniprot);
                    return;
                }}
                const width = protein.protbox_width || protboxDefaults.width;
                const height = protein.protbox_height || protboxDefaults.height;
                const x = Math.round((svgX - width / 2));
                const displayY = svgY - height / 2;
                const y = boxYStretch ? Math.round(displayY / boxYStretch) : Math.round(displayY);
                const newId = String(++protboxCounter);
                const geneSymbol = protein.gene_symbol || protein.label || protein.backup_label || uniprot;
                const newProtbox = {{
                    protbox_id: newId,
                    proteins: [uniprot],
                    selected_uniprot: uniprot,
                    backup_label: geneSymbol,
                    x,
                    y,
                    width,
                    height,
                    ptm_overrides: {{ [uniprot]: {{}} }}
                }};
                protBoxes.push(newProtbox);
                currentSelected[newId] = uniprot;
                renderProtbox(newProtbox, protBoxes.length - 1);
                registerProtboxBaseGeometry(newProtbox);
                const ptmEntries = Object.entries(protein.PTMs || {{}});
                ptmEntries.forEach(([ptmKey], idx) => {{
                    const preferredSnapKey = prioritizedPtmPositions[idx] || null;
                    spawnPtmForProtbox(newId, uniprot, ptmKey, {{
                        preferredSnapKey,
                        resetLabelPosition: true,
                        resetSymbolPosition: true,
                        recordHistory: false
                    }});
                }});
                const proteinPayload = (() => {{
                    try {{
                        return JSON.parse(JSON.stringify(protein));
                    }} catch (err) {{
                        console.warn('Unable to clone protein payload for add_protbox', err);
                        return protein;
                    }}
                }})();
                Shiny?.setInputValue('add_protbox', {{
                    protbox: newProtbox,
                    uniprot,
                    protein: proteinPayload,
                    timestamp: Date.now()
                }}, {{ priority: 'event' }});
                if (mkHistory && options.recordHistory !== false) {{
                    const snapshot = cloneData(newProtbox);
                    if (snapshot) {{
                        const entry = {{
                            kind: 'protbox-add',
                            protbox: snapshot,
                            index: protBoxes.length - 1
                        }};
                        entry.handlers = {{
                            undo: () => mkHistory.runWithoutRecording(() => {{
                                deleteProtboxById(snapshot.protbox_id, {{ suppressHistory: true }});
                            }}),
                            redo: () => mkHistory.runWithoutRecording(() => {{
                                restoreProtboxSnapshot(snapshot, entry.index);
                            }})
                        }};
                        mkHistory.recordAction(entry);
                    }}
                }}
            }};
            const createCompoundAtPosition = (hmdbId, svgX, svgY, options = {{}}) => {{
                const key = String(hmdbId || '').trim();
                if (!key) return;
                const metabolite = metaboliteCatalog[key];
                if (!metabolite) {{
                    console.warn('No metabolite data for', hmdbId);
                    return;
                }}
                const newCompound = {{
                    hmdb_id: key,
                    pathway_match_id: metabolite.wikipedia_id || metabolite.kegg_id || '',
                    kegg_compound: metabolite.kegg_id ? `cpd:${{metabolite.kegg_id}}` : '',
                    label: metabolite.display_label || metabolite.wikipedia_id || metabolite.name || key,
                    x: Math.round(svgX),
                    y: Math.round(svgY),
                    width: 8,
                    height: 8,
                    fgcolor: '#000000',
                    bgcolor: '#FFFFFF',
                    graphics_type: 'circle',
                    tooltip: metabolite.tooltip || '',
                    tooltip_html: metabolite.tooltip_html || ''
                }};
                Object.keys(metabolite || {{}}).forEach((field) => {{
                    if (/^(fold_change|fc_color)_\\d+$/.test(field)) {{
                        newCompound[field] = metabolite[field];
                    }}
                }});
                compounds.push(newCompound);
                renderCompound(newCompound, compounds.length - 1, {{ recordHistory: options.recordHistory !== false }});
            }};
            const switchProtein = (protboxId, newUniprot) => {{
                const pb = protBoxes.find(p => p.protbox_id === protboxId);
                if (!pb) return;
                currentSelected[protboxId] = newUniprot;
                const rect = draw.find(`[data-id="${{protboxId}}"]`)[0];
                const text = draw.find(`[data-id="${{protboxId}}_label"]`)[0];
                const newProtein = ensureProteinRecord(newUniprot) || {{}};
                const newLabel = debugMode ? String(protboxId) : (newProtein.label || pb.backup_label || 'Unknown');
                const newLabelColor = newProtein.label_color || [0, 0, 0];
                const outlineRgb = proteinOutlineColor(newProtein);
                const labelRgb = labelRuleColor(newProtein, 'protein')
                    || (Array.isArray(newLabelColor) && newLabelColor.length === 3 ? `rgb(${{newLabelColor.join(',')}})` : 'black');
                rect.stroke({{ color: outlineRgb, width: protOutlineWidth }});
                text.text(newLabel).fill(labelRgb);
                // The More popup restores a label to its recorded original color; record this protein's,
                // and keep a Fixed label color on top of it.
                if ('mkAppearanceOriginalfill' in text.node.dataset) text.node.dataset.mkAppearanceOriginalfill = labelRgb;
                if (activeAppearance && activeAppearance.protein_text_enabled === true && activeAppearance.protein_text) {{
                    text.fill(activeAppearance.protein_text);
                }}
                const ptmTypes = ['ptm-shape', 'ptm-label', 'ptm-symbol', 'ptm-shape-segment', 'ptm-shape-outline', 'ptm-internal-label', 'ptm-internal-symbol'];
                const toRemove = elementGroups[protboxId].filter(el => ptmTypes.includes(el.element.attr('data-type')));
                toRemove.forEach(({{element}}) => element.remove());
                ptmTagObstacles = null;
                elementGroups[protboxId] = elementGroups[protboxId].filter(el => !ptmTypes.includes(el.element.attr('data-type')));
                let northHas = false, southHas = false, westHas = false, eastHas = false;
                const originalX = pb.x || 0;
                const originalY = pb.y || 0;
                const currentX = rect.x();
                const currentY = rect.y();
                syncProtboxSegments(protboxId, newProtein, rect, currentX, currentY, rect.width(), rect.height());
                const spacing = settings.ptm_circle_spacing || 4;
                protboxSnapPoints[protboxId] = buildProtboxSnapMap(currentX, currentY, rect.width(), rect.height(), spacing);
                const claimedSnapKeys = new Set();
                const deltaX = currentX - originalX;
                const deltaY = currentY - originalY;
                const overrideMapForProt = pb?.ptm_overrides?.[newUniprot] || null;
                for (const [ptm_key, ptm] of Object.entries(newProtein.PTMs || {{}})) {{
                    if (!ptm_key || !ptm) continue;
                    const override = overrideMapForProt && overrideMapForProt[ptm_key] ? overrideMapForProt[ptm_key] : null;
                    if (override?.hidden) {{
                        continue;
                    }}
                    const ptmMeta = {{ uniprot: newUniprot, ptmKey: ptm_key }};
                    const rawPtmPos = override && Object.prototype.hasOwnProperty.call(override,'ptm_position') ? (override.ptm_position || '') : (ptm.ptm_position || '');
                    const blockedPtmPos = (isBlockedPtmPosition(rawPtmPos) ||
                        (override?.placement_automatic !== false && isAutomaticPtmPositionBlocked(protboxId, rawPtmPos))) ? rawPtmPos : null;
                    const normalizedRawPtmPos = String(rawPtmPos || '').toUpperCase();
                    let resolvedShapeX = resolvePtmShapeCoordinate(override, ptm, 'shape_x');
                    let resolvedShapeY = resolvePtmShapeCoordinate(override, ptm, 'shape_y');
                    let ptm_pos = blockedPtmPos ? '' : rawPtmPos;
                    if (blockedPtmPos) {{
                        const replacementSnap = pickFreeSnap(protboxId, ptmSnapRadius, getBlockedPtmReplacementOrder(blockedPtmPos), claimedSnapKeys);
                        if (replacementSnap) {{
                            resolvedShapeX = replacementSnap.x - deltaX;
                            resolvedShapeY = replacementSnap.y - deltaY;
                            ptm_pos = replacementSnap.key || '';
                        }} else continue;
                    }} else if (normalizedRawPtmPos && claimedSnapKeys.has(normalizedRawPtmPos)) {{
                        const replacementSnap = pickFreeSnap(protboxId, ptmSnapRadius, [normalizedRawPtmPos], claimedSnapKeys);
                        if (replacementSnap) {{
                            resolvedShapeX = replacementSnap.x - deltaX;
                            resolvedShapeY = replacementSnap.y - deltaY;
                            ptm_pos = replacementSnap.key || '';
                        }} else {{
                            ptm_pos = '';
                        }}
                    }}
                    if (resolvedShapeX === null || resolvedShapeY === null) {{
                        continue;
                    }}
                    const ptmTagPick = (override?.placement_automatic !== false && !override?.label_manual)
                        ? pickPtmTagPlacement(protboxId, ptm, ptm_pos || normalizedRawPtmPos, claimedSnapKeys) : null;
                    if (ptmTagPick) {{
                        resolvedShapeX = ptmTagPick.x - deltaX;
                        resolvedShapeY = ptmTagPick.y - deltaY;
                        ptm_pos = ptmTagPick.key;
                    }}
                    const adjusted_ptmX = resolvedShapeX + deltaX;
                    const adjusted_ptmY = resolvedShapeY + deltaY;
                    const ptmOutline = entityOutlineColor(ptm);
                    const {{ shapeObj }} = createPtmShapeObject(ptm, adjusted_ptmX, adjusted_ptmY, ptmOutline);
                    if (ptm_pos) {{
                        shapeObj.attr({{ 'data-pos-key': ptm_pos }});
                    }}
                    if (ptmTagPick?.crowded) shapeObj.attr({{ 'data-ptm-crowded': '' }});
                    const shapeId = ptmElementId(protboxId, newUniprot, ptm_key, 'shape');
                    shapeObj.attr({{
                        'data-id': shapeId,
                        'data-type': 'ptm-shape',
                        'data-protbox-id': protboxId
                    }});
                    elementGroups[protboxId].push({{ element: shapeObj, offsetX: adjusted_ptmX - currentX, offsetY: adjusted_ptmY - currentY, jsonX: adjusted_ptmX, jsonY: adjusted_ptmY }});
                    bindPtmTooltipHover(shapeObj, ptm);
                    syncPtmShapeSegments(protboxId, shapeId, ptm, shapeObj);
                    makeDraggable(shapeObj, 'ptm-shape', shapeId, protboxId);
                    bindPtmContextMenu(shapeObj, protboxId, ptmMeta);
                    if (ptm_pos) {{
                        claimedSnapKeys.add(String(ptm_pos).toUpperCase());
                    }}
                    if (ptm_pos.startsWith('N')) northHas = true;
                    else if (ptm_pos.startsWith('S')) southHas = true;
                    else if (ptm_pos.startsWith('W')) westHas = true;
                    else if (ptm_pos.startsWith('E')) eastHas = true;
                    const shapeCenter = getPtmShapeCenter(shapeObj);
                    const shape_center_x = shapeCenter.x;
                    const shape_center_y = shapeCenter.y;
                    Shiny?.setInputValue('element_moved', {{ type: 'ptm-shape', id: shapeId, x: shape_center_x, y: shape_center_y, protbox_id: protboxId, ptm_position: ptm_pos || null }}, {{ priority: 'event' }});
                    if (!shouldUseInternalTemporalPtmText(ptm) && ptm.label) {{
                        const ld = labelDefaults[ptm_pos] || [];
                        const fallbackLabelX = toFiniteNumber(ptm.label_x);
                        const fallbackLabelY = toFiniteNumber(ptm.label_y);
                        const baseLabelX = fallbackLabelX !== null ? fallbackLabelX : resolvedShapeX + (typeof ld[0] === 'number' ? ld[0] : 0);
                        const baseLabelY = fallbackLabelY !== null ? fallbackLabelY : resolvedShapeY + (typeof ld[1] === 'number' ? ld[1] : 0);
                        const resolvedLabelX = resolveCoordinate(override?.label_x, baseLabelX) ?? baseLabelX;
                        const resolvedLabelY = resolveCoordinate(override?.label_y, baseLabelY) ?? baseLabelY;
                        const adjusted_labelX = resolvedLabelX + deltaX;
                        const adjusted_labelY = resolvedLabelY + deltaY;
                        const labelColor = Array.isArray(ptm.label_color) && ptm.label_color.length === 3 ? `rgb(${{ptm.label_color.join(',')}})` : 'black';
                        const labelCenter = (override?.label_centering || ptm.label_centering || (ld[2] || 'center')).toLowerCase();
                        const textAnchor = anchorMap[labelCenter] || 'middle';
                        const labelId = ptmElementId(protboxId, newUniprot, ptm_key, 'label');
                        const labelText = protboxGroup.text(ptm.label).font({{ size: settings.ptm_label_size || 10, family: settings.ptm_label_font || 'Arial', anchor: textAnchor, leading: '1.2em' }}).fill(labelColor).attr({{x:adjusted_labelX,y:adjusted_labelY,'dominant-baseline':'central','data-id': labelId, 'data-type': 'ptm-label','data-ptm-shape':shapeObj.attr('data-ptm-shape'), 'data-pos-key':ptm_pos || '', 'data-protbox-id': protboxId }});
                        applyPtmLabelDistance(labelText.node);
                        elementGroups[protboxId].push({{ element: labelText, offsetX: adjusted_labelX - currentX, offsetY: adjusted_labelY - currentY, jsonX: adjusted_labelX, jsonY: adjusted_labelY }});
                        bindPtmTooltipHover(labelText, ptm);
                        makeDraggable(labelText, 'ptm-label', labelId, protboxId);
                        bindPtmContextMenu(labelText, protboxId, ptmMeta);
                        Shiny?.setInputValue('element_moved', {{ type: 'ptm-label', id: labelId, x: adjusted_labelX, y: adjusted_labelY, protbox_id: protboxId }}, {{ priority: 'event' }});
                    }}
                    if (!shouldUseInternalTemporalPtmText(ptm) && (ptm.symbol || ptm.symbol_icon)) {{
                        const fallbackSymbolX = toFiniteNumber(ptm.symbol_x);
                        const fallbackSymbolY = toFiniteNumber(ptm.symbol_y);
                        const baseSymbolX = fallbackSymbolX !== null ? fallbackSymbolX : resolvedShapeX;
                        const baseSymbolY = fallbackSymbolY !== null ? fallbackSymbolY : resolvedShapeY;
                        const resolvedSymbolX = resolveCoordinate(override?.symbol_x, baseSymbolX) ?? baseSymbolX;
                        const resolvedSymbolY = resolveCoordinate(override?.symbol_y, baseSymbolY) ?? baseSymbolY;
                        const adjusted_symbolX = resolvedSymbolX + deltaX;
                        const adjusted_symbolY = resolvedSymbolY + deltaY;
                        const symbolId = ptmElementId(protboxId, newUniprot, ptm_key, 'symbol');
                        const symbolSizeRaw = Number(ptm.symbol_size || settings.ptm_label_size || 10);
                        const symbolSize = Number.isFinite(symbolSizeRaw) && symbolSizeRaw > 0 ? symbolSizeRaw : 10;
                        if (ptm.symbol_icon) {{
                            const symbolImage = protboxGroup.image(ptm.symbol_icon)
                                .size(symbolSize, symbolSize)
                                .move(adjusted_symbolX - (symbolSize / 2), adjusted_symbolY - (symbolSize / 2))
                                .attr({{ 'data-id': symbolId, 'data-type': 'ptm-symbol', 'pointer-events': 'none', 'data-protbox-id': protboxId }});
                            elementGroups[protboxId].push({{
                                element: symbolImage,
                                offsetX: (adjusted_symbolX - (symbolSize / 2)) - currentX,
                                offsetY: (adjusted_symbolY - (symbolSize / 2)) - currentY,
                                jsonX: adjusted_symbolX,
                                jsonY: adjusted_symbolY
                            }});
                        }} else {{
                            const symbolColor = Array.isArray(ptm.symbol_color) && ptm.symbol_color.length === 3 ? `rgb(${{ptm.symbol_color.join(',')}})` : 'black';
                            const symbolText = protboxGroup.text(ptm.symbol).font({{ size: symbolSize, family: ptm.symbol_font || settings.ptm_label_font || 'Arial', anchor: 'middle', leading: '1.2em' }}).fill(symbolColor).attr({{x:adjusted_symbolX,y:adjusted_symbolY,'dominant-baseline':'central','data-id': symbolId, 'data-type': 'ptm-symbol', 'pointer-events': 'none', 'data-protbox-id': protboxId }});
                            elementGroups[protboxId].push({{ element: symbolText, offsetX: adjusted_symbolX - currentX, offsetY: adjusted_symbolY - currentY, jsonX: adjusted_symbolX, jsonY: adjusted_symbolY }});
                        }}
                        Shiny?.setInputValue('element_moved', {{ type: 'ptm-symbol', id: symbolId, x: adjusted_symbolX, y: adjusted_symbolY, protbox_id: protboxId }}, {{ priority: 'event' }});
                    }}
                    if (ptmTagPick) {{
                        const tagLabel = draw.findOne(`[data-id="${{ptmElementId(protboxId, newUniprot, ptm_key, 'label')}}"]`);
                        if (tagLabel) tagLabel.attr({{ x: ptmTagPick.labelX, y: ptmTagPick.labelY, 'text-anchor': 'start' }});
                    }} else {{
                        notePtmTagObstacles(protboxId, newUniprot, ptm_key);
                    }}
                    recordPtmOverride(protboxId, newUniprot, ptm_key, {{
                        placement_automatic: override ? !!override.placement_automatic : true,
                        shape_x: adjusted_ptmX,
                        shape_y: adjusted_ptmY,
                        ptm_position: ptm_pos || null,
                        label_x: (() => {{
                            const fallbackLabelXVal = toFiniteNumber(ptm.label_x);
                            const baseLabelXVal = fallbackLabelXVal !== null ? fallbackLabelXVal : resolvedShapeX;
                            return (resolveCoordinate(override?.label_x, baseLabelXVal) ?? baseLabelXVal) + deltaX;
                        }})(),
                        label_y: (() => {{
                            const fallbackLabelYVal = toFiniteNumber(ptm.label_y);
                            const baseLabelYVal = fallbackLabelYVal !== null ? fallbackLabelYVal : resolvedShapeY;
                            return (resolveCoordinate(override?.label_y, baseLabelYVal) ?? baseLabelYVal) + deltaY;
                        }})(),
                        label_centering: override?.label_centering || ptm.label_centering || 'center',
                        symbol_x: (() => {{
                            const fallbackSymbolXVal = toFiniteNumber(ptm.symbol_x);
                            const baseSymbolXVal = fallbackSymbolXVal !== null ? fallbackSymbolXVal : resolvedShapeX;
                            return (resolveCoordinate(override?.symbol_x, baseSymbolXVal) ?? baseSymbolXVal) + deltaX;
                        }})(),
                        symbol_y: (() => {{
                            const fallbackSymbolYVal = toFiniteNumber(ptm.symbol_y);
                            const baseSymbolYVal = fallbackSymbolYVal !== null ? fallbackSymbolYVal : resolvedShapeY;
                            return (resolveCoordinate(override?.symbol_y, baseSymbolYVal) ?? baseSymbolYVal) + deltaY;
                        }})()
                    }});
                    if (ptmTagPick) {{
                        recordPtmOverride(protboxId, newUniprot, ptm_key, {{
                            label_x: ptmTagPick.labelX, label_y: ptmTagPick.labelY, label_centering: 'left',
                            symbol_x: ptmTagPick.symbolX, symbol_y: ptmTagPick.symbolY
                        }});
                    }}
                }}
                protboxHandleDists[protboxId] = {{North: northHas ? 10 : 5, South: southHas ? 10 : 5, West: westHas ? 10 : 5, East: eastHas ? 10 : 5}};
                updateHandleDists(protboxId);
                if (attachments[protboxId]) {{
                    Object.keys(attachments[protboxId]).forEach(side => updateArrowPositions(protboxId, side));
                }}
                // The PTM asterisk belongs to the protein now shown: replace the previous
                // protein's marker so it reflects only the new protein's hidden PTMs.
                for (let i = ptmOverflowEntries.length - 1; i >= 0; i--) {{
                    if (ptmOverflowEntries[i].protboxId !== protboxId) continue;
                    const oldMarker = ptmOverflowEntries[i].marker;
                    elementGroups[protboxId] = elementGroups[protboxId].filter(el => el.element !== oldMarker);
                    oldMarker.remove();
                    ptmOverflowEntries.splice(i, 1);
                }}
                const newPtmKeys = Object.keys(newProtein.PTMs || {{}});
                if (newPtmKeys.length) {{
                    const markerX = currentX + rect.width() - 4.5;
                    const markerY = currentY + 5.5;
                    const marker = protboxGroup.text('*').font({{ size: 9, family: 'Arial', weight: 'bold', anchor: 'middle' }}).fill('#000000').stroke({{ color: '#ffffff', width: 1.25, linejoin: 'round' }}).attr({{
                        x: markerX, y: markerY, 'dominant-baseline': 'central', 'paint-order': 'stroke fill', 'stroke-opacity': 0.6,
                        'data-id': protboxId + '_ptm_overflow', 'data-type': 'ptm-overflow-indicator', 'pointer-events': 'none'
                    }});
                    elementGroups[protboxId].push({{ element: marker, offsetX: rect.width() - 4.5, offsetY: 5.5, jsonX: markerX, jsonY: markerY }});
                    ptmOverflowEntries.push({{ marker, protboxId, uniprot: newUniprot, keys: newPtmKeys }});
                }}
                refreshPtmOverflowIndicators();
                Shiny?.setInputValue('protein_switched', {{ protbox_id: protboxId, uniprot: newUniprot }}, {{ priority: 'event' }});
            }};
            
            
            // --- COMPOUNDS ---
            compounds.forEach((compound, idx) => renderCompound(compound, idx));


            // --- TEXT BLOCKS / MAP LABELS ---
            if (showTextBoxes) {{
              const shapes = textBlocks.filter(tb => tb && tb.shape_type);
              const nonShapes = textBlocks.filter(tb => !tb || !tb.shape_type);
              shapes.sort((a, b) => {{
                const areaA = (Number(a.width) || 0) * (Number(a.height) || 0);
                const areaB = (Number(b.width) || 0) * (Number(b.height) || 0);
                return areaB - areaA; // larger first => lower z
              }});
              const orderedTextBlocks = [...shapes, ...nonShapes];
              orderedTextBlocks.forEach((tb, idx) => {{
                try {{
                  renderTextBox(tb, idx);
                }} catch (err) {{
                  console.error('renderTextBox failed', err, tb);
                  const dbg = document.getElementById('debug_json');
                  if (dbg) dbg.textContent = 'Client error rendering text box: ' + (err?.message || err);
                }}
              }});
            }}



            
            const attachedBy = {{}};
            arrows.forEach((arrow, index) => {{
                if (!arrow) return;
                const arrowId = arrowIdFromIndex(index);
                if (!arrowId) return;
                ['1', '2'].forEach(num => {{
                    const attA = arrow[`attached_arrow_${{num}}`];
                    const attE = arrow[`attached_end_${{num}}`];
                    if (attA && attE) {{
                        attachedBy[attA] = attachedBy[attA] || {{start: [], end: []}};
                        attachedBy[attA][attE].push({{slave: arrowId, slaveEnd: num === '1' ? 'start' : 'end'}});
                    }}
                }});
            }});
            arrows.forEach((arrow, index) => {{
                if (!arrow) return;
                const arrowId = arrowIdFromIndex(index);
                if (!arrowId) return;
                const id1 = arrow.protbox_id_1;
                const side1 = arrow.protbox_id_1_side;
                if (id1 && side1 && protboxMap[id1]) {{
                    attachments[id1] = attachments[id1] || {{}};
                    attachments[id1][side1] = attachments[id1][side1] || [];
                    attachments[id1][side1].push({{ type: 'start', arrow, arrowId, side: side1 }});
                }}
                const id2 = arrow.protbox_id_2;
                const side2 = arrow.protbox_id_2_side;
                if (id2 && side2 && protboxMap[id2]) {{
                    attachments[id2] = attachments[id2] || {{}};
                    attachments[id2][side2] = attachments[id2][side2] || [];
                    attachments[id2][side2].push({{ type: 'end', arrow, arrowId, side: side2 }});
                }}
            }});
            Object.keys(attachments).forEach(protboxId => {{
                Object.keys(attachments[protboxId]).forEach(side => {{
                    attachments[protboxId][side].sort((a, b) => {{
                        const targetIdA = a.type === 'start' ? a.arrow.protbox_id_2 : a.arrow.protbox_id_1;
                        const targetIdB = b.type === 'start' ? b.arrow.protbox_id_2 : b.arrow.protbox_id_1;
                        const isHorizontal = side === 'North' || side === 'South';
                        const keyA = isHorizontal ? (protboxMap[targetIdA]?.x || 0) + (protboxMap[targetIdA]?.width || 0) / 2 : (protboxMap[targetIdA]?.y || 0) + (protboxMap[targetIdA]?.height || 0) / 2;
                        const keyB = isHorizontal ? (protboxMap[targetIdB]?.x || 0) + (protboxMap[targetIdB]?.width || 0) / 2 : (protboxMap[targetIdB]?.y || 0) + (protboxMap[targetIdB]?.height || 0) / 2;
                        return keyA - keyB;
                    }});
                }});
            }});
            initializeGroupState();
            const drawArrows = (arrowList, options = {{}}) => {{
                const force = options.force === true;
                if (!showArrows && !force) return;
                arrowList.forEach((arrow, index) => {{
                    try {{
                        const sourceIndex = arrows.indexOf(arrow);
                        const arrowId = arrowIdFromIndex(sourceIndex);
                        if (!arrowId) return;
                        const id1 = arrow.protbox_id_1, side1 = arrow.protbox_id_1_side, box1 = protboxMap[id1];
                        const id2 = arrow.protbox_id_2, side2 = arrow.protbox_id_2_side, box2 = protboxMap[id2];
                        let x1, y1;
                        if (arrow.attached_arrow_1) {{
                            const attId = arrow.attached_arrow_1;
                            const attEnd = arrow.attached_end_1;
                            const attLine = draw.find(`[data-id="${{attId}}"]`)[0];
                            x1 = parseFloat(attLine.attr(attEnd === 'start' ? 'x1' : 'x2'));
                            y1 = parseFloat(attLine.attr(attEnd === 'start' ? 'y1' : 'y2'));
                        }} else if (id1 && side1 && box1) {{
                            const attachList1 = attachments[id1][side1] || [];
                            let frac1 = arrow.line === 'dashed_arrow' ? 0.5 : (attachList1.findIndex(att => att.arrow === arrow) + 1) / (attachList1.length + 1);
                            const width1 = box1.width || 46, height1 = box1.height || 17;
                            const handleDist1 = arrow.line === 'dashed_arrow' ? 0 : protboxHandleDists[id1]?.[side1] || 5;
                            if (side1 === 'North') {{ x1 = box1.x + frac1 * width1; y1 = box1.y - handleDist1; }}
                            else if (side1 === 'South') {{ x1 = box1.x + frac1 * width1; y1 = box1.y + height1 + handleDist1; }}
                            else if (side1 === 'West') {{ x1 = box1.x - handleDist1; y1 = box1.y + frac1 * height1; }}
                            else if (side1 === 'East') {{ x1 = box1.x + width1 + handleDist1; y1 = box1.y + frac1 * height1; }}
                        }} else {{
                            x1 = arrow.x1 || 0;
                            y1 = arrow.y1 || 0;
                        }}
                        let x2, y2;
                        if (arrow.attached_arrow_2) {{
                            const attId = arrow.attached_arrow_2;
                            const attEnd = arrow.attached_end_2;
                            const attLine = draw.find(`[data-id="${{attId}}"]`)[0];
                            x2 = parseFloat(attLine.attr(attEnd === 'start' ? 'x1' : 'x2'));
                            y2 = parseFloat(attLine.attr(attEnd === 'start' ? 'y1' : 'y2'));
                        }} else if (id2 && side2 && box2) {{
                            const attachList2 = attachments[id2][side2] || [];
                            let frac2 = arrow.line === 'dashed_arrow' ? 0.5 : (attachList2.findIndex(att => att.arrow === arrow) + 1) / (attachList2.length + 1);
                            const width2 = box2.width || 46, height2 = box2.height || 17;
                            const handleDist2 = arrow.line === 'dashed_arrow' ? 0 : protboxHandleDists[id2]?.[side2] || 5;
                            if (side2 === 'North') {{ x2 = box2.x + frac2 * width2; y2 = box2.y - handleDist2; }}
                            else if (side2 === 'South') {{ x2 = box2.x + frac2 * width2; y2 = box2.y + height2 + handleDist2; }}
                            else if (side2 === 'West') {{ x2 = box2.x - handleDist2; y2 = box2.y + frac2 * height2; }}
                            else if (side2 === 'East') {{ x2 = box2.x + width2 + handleDist2; y2 = box2.y + frac2 * height2; }}
                        }} else {{
                            x2 = arrow.x2 || 0;
                            y2 = arrow.y2 || 0;
                        }}
                        arrow.x1 = Number(x1 || 0);
                        arrow.y1 = Number(y1 || 0);
                        arrow.x2 = Number(x2 || 0);
                        arrow.y2 = Number(y2 || 0);
                        const lineType = arrow.line || 'arrow';
                        const baseLineType = getArrowBaseType(arrow);
                        const arrowColor = arrow.color || 'black';
                        let strokeOpts = {{ color: arrowColor, width: 1 }};
                        if (lineType.startsWith('dashed') || arrow.dashed) {{ strokeOpts.dasharray = '5,5'; }}
                        const hitboxWidth = 22; // make hit area larger (approx +6px padding each side)
                        let hitbox = null;
                        let line = null;
                        const pathStr = buildArrowPathString(arrow);
                        hitbox = arrowGroup.path(pathStr).fill('none').stroke({{ color: 'transparent', width: hitboxWidth }}).attr({{ 'data-id': arrowId + '_hit', 'data-type': 'arrow-hitbox', 'data-arrow-id': arrowId, 'x1': x1, 'y1': y1, 'x2': x2, 'y2': y2 }});
                        line = arrowGroup.path(pathStr).fill('none').stroke(strokeOpts).attr({{ 'data-id': arrowId, 'data-type': 'arrow', 'data-line-type': lineType, 'pointer-events': 'none', 'x1': x1, 'y1': y1, 'x2': x2, 'y2': y2 }});
                        const arrowSize = 5;
                        let arrowHead = null;
                        if (baseLineType === 'arrow') {{
                            const angle = getArrowTangentAngle(arrow, false);
                            const decor = getArrowDecorPoints(x2, y2, angle, arrowSize);
                            arrowHead = arrowGroup.polygon([[decor.tip.x, decor.tip.y],[decor.left.x, decor.left.y],[decor.right.x, decor.right.y]]).fill(arrowColor).stroke({{ color: arrowColor, width: 0 }}).attr({{ 'data-id': arrowId + '_head', 'data-type': 'arrow-head' }});
                        }} else if (baseLineType === 'inhibition') {{
                            const angle = getArrowTangentAngle(arrow, false);
                            const barAngle = getArrowInhibitorBarAngle(arrow, angle);
                            const bar = getArrowInhibitorBar(x2, y2, barAngle, arrowSize);
                            arrowHead = arrowGroup.line(bar.left.x, bar.left.y, bar.right.x, bar.right.y).stroke({{ color: arrowColor, width: 1 }}).attr({{ 'data-id': arrowId + '_head', 'data-type': 'arrow-head' }});
                        }} else if (SHAPED_ARROW_HEAD_TYPES.has(baseLineType)) {{
                            arrowHead = drawShapedArrowHead(arrowId, baseLineType, x2, y2, getArrowTangentAngle(arrow, false), arrowColor);
                        }}
                        arrowHandleGroups[arrowId] = arrowHandleGroups[arrowId] || {{ startHandle: null, endHandle: null, midHandle: null, headHitbox: null }};
                        makeDraggable(hitbox, 'arrow', arrowId);
                        const openArrowMenu = (evt) => {{
                            const additive = evt && (evt.ctrlKey || evt.metaKey);
                            selectElement(hitbox, 'arrow', arrowId, null, {{ additive, toggle: additive }});
                            if (shouldShowGroupMenu('arrow', arrowId)) {{
                                showGroupingMenu(evt, {{ mode: 'create' }});
                                return;
                            }}
                            showArrowMenu(evt, arrowId);
                        }};
                        hitbox.node.addEventListener('contextmenu', openArrowMenu);
                        if (line && line.node) line.node.addEventListener('contextmenu', openArrowMenu);
                        if (arrowHead && arrowHead.node) arrowHead.node.addEventListener('contextmenu', openArrowMenu);
                        refreshArrowGeometry(arrowId);
                    }} catch (e) {{ }}
                }});
            }};
            if (arrows?.length) {{
                const nonLines = arrows.filter(a => a && a.line !== 'line');
                const lines = arrows.filter(a => a && a.line === 'line');
                drawArrows(nonLines);
                drawArrows(lines);
            }}
            const runWarmMovableElements = warmMovableElements();
            runWarmMovableElements();
            draw.node.addEventListener('contextmenu', e => {{
                const meta = resolveGroupingMeta(e.target);
                if (meta) {{
                    let metaKey = null;
                    if (meta.type === 'group') {{
                        metaKey = selectionKey('group', meta.id);
                    }} else if (meta.type === 'prot-box') {{
                        metaKey = selectionKey('prot-box', meta.id);
                    }} else if (meta.protboxId) {{
                        metaKey = selectionKey('prot-box', meta.protboxId);
                    }} else if (meta.type) {{
                        metaKey = selectionKey(meta.type, meta.id);
                    }}
                    const isSelected = metaKey ? selectionMap.has(metaKey) : false;
                    if (meta.type === 'group' && isSelected) {{
                        e.preventDefault();
                        e.stopPropagation();
                        showGroupingMenu(e, {{ mode: 'group', groupId: meta.id }});
                        return;
                    }}
                    if (selectionMap.size > 1 && isSelected) {{
                        e.preventDefault();
                        e.stopPropagation();
                        const opt = {{ mode: 'create' }};
                        if (meta.type === 'prot-box') opt.targetProtboxId = meta.id;
                        showGroupingMenu(e, opt);
                        return;
                    }}
                }}
                if (!isBackgroundTarget(e.target)) return;
                e.preventDefault();
                const existingMenu = document.querySelector('.context-menu');
                if (existingMenu) existingMenu.remove();
                const rect = draw.node.getBoundingClientRect();
                const screenX = e.clientX - rect.left;
                const screenY = e.clientY - rect.top;
                const svgX = viewBox.x + (screenX / rect.width) * viewBox.width;
                const svgY = viewBox.y + (screenY / rect.height) * viewBox.height;
                const menu = document.createElement('div');
                menu.className = 'context-menu';
                menu.style.position = 'absolute';
                const rootPos = toContainerPosition(e);
                menu.style.left = `${{rootPos.x + menuOffsetX}}px`;
                menu.style.top = `${{rootPos.y + menuOffsetY}}px`;
                menu.style.backgroundColor = 'white';
                menu.style.border = '1px solid #ccc';
                menu.style.padding = '2px 0';
                menu.style.fontSize = '12px';
                menu.style.zIndex = '1000';
                const ul = document.createElement('ul');
                ul.style.listStyle = 'none';
                ul.style.margin = '0';
                ul.style.padding = '0';
                const liAddInteraction = document.createElement('li');
                liAddInteraction.textContent = 'Add Arrow';
                liAddInteraction.style.padding = '4px 8px';
                liAddInteraction.style.cursor = 'pointer';
                liAddInteraction.style.position = 'relative';
                const interactionSubmenu = document.createElement('ul');
                interactionSubmenu.style.position = 'absolute';
                interactionSubmenu.style.left = '100%';
                interactionSubmenu.style.top = '0';
                interactionSubmenu.style.backgroundColor = 'white';
                interactionSubmenu.style.border = '1px solid #ccc';
                interactionSubmenu.style.padding = '0';
                interactionSubmenu.style.margin = '0';
                interactionSubmenu.style.display = 'none';
                interactionSubmenu.style.listStyle = 'none';
                const liAddText = document.createElement('li');
                liAddText.textContent = 'Add Text Box';
                liAddText.style.padding = '4px 8px';
                liAddText.style.cursor = 'pointer';
                liAddText.addEventListener('click', () => {{
                    addNewTextBox(svgX, svgY);
                    menu.remove();
                }});
                const createInteractionItem = (iconType, type, options = {{}}) => {{
                    const dashed = options.dashed === true;
                    const label = options.label || (type.charAt(0).toUpperCase() + type.slice(1));
                    const interactionLi = document.createElement('li');
                    interactionLi.style.padding = '4px 8px';
                    interactionLi.style.cursor = 'pointer';
                    interactionLi.style.display = 'flex';
                    interactionLi.style.alignItems = 'center';
                    interactionLi.title = label;
                    const svgNS = 'http://www.w3.org/2000/svg';
                    const icon = document.createElementNS(svgNS, 'svg');
                    icon.setAttribute('width', '56');
                    icon.setAttribute('height', '18');
                    icon.setAttribute('viewBox', '0 0 56 18');
                    icon.style.display = 'block';
                    const line = document.createElementNS(svgNS, 'line');
                    line.setAttribute('x1', '6');
                    line.setAttribute('y1', '9');
                    line.setAttribute('x2', '50');
                    line.setAttribute('y2', '9');
                    line.setAttribute('stroke', '#222');
                    line.setAttribute('stroke-width', '2');
                    line.setAttribute('stroke-linecap', 'round');
                    if (dashed) line.setAttribute('stroke-dasharray', '5,4');
                    icon.appendChild(line);
                    if (iconType === 'arrow') {{
                        const poly = document.createElementNS(svgNS, 'polygon');
                        poly.setAttribute('points', '44,4 52,9 44,14');
                        poly.setAttribute('fill', '#222');
                        icon.appendChild(poly);
                    }} else if (iconType === 'inhibition') {{
                        const bar = document.createElementNS(svgNS, 'line');
                        bar.setAttribute('x1', '48');
                        bar.setAttribute('y1', '5');
                        bar.setAttribute('x2', '48');
                        bar.setAttribute('y2', '13');
                        bar.setAttribute('stroke', '#222');
                        bar.setAttribute('stroke-width', '2.5');
                        if (dashed) bar.setAttribute('stroke-dasharray', '5,4');
                        icon.appendChild(bar);
                    }} else if (iconType === 'circle') {{
                        const ring = document.createElementNS(svgNS, 'circle');
                        ring.setAttribute('cx', '47');
                        ring.setAttribute('cy', '9');
                        ring.setAttribute('r', '4');
                        ring.setAttribute('fill', '#ffffff');
                        ring.setAttribute('stroke', '#222');
                        ring.setAttribute('stroke-width', '2');
                        icon.appendChild(ring);
                    }} else if (iconType === 'binding') {{
                        const barb = document.createElementNS(svgNS, 'polygon');
                        barb.setAttribute('points', '52,9 44,4 47,9 44,14');
                        barb.setAttribute('fill', '#222');
                        icon.appendChild(barb);
                    }} else if (iconType === 'cleavage') {{
                        const cut = document.createElementNS(svgNS, 'polyline');
                        cut.setAttribute('points', '46,9 46,2 52,16');
                        cut.setAttribute('fill', 'none');
                        cut.setAttribute('stroke', '#222');
                        cut.setAttribute('stroke-width', '1.5');
                        icon.appendChild(cut);
                    }}
                    interactionLi.appendChild(icon);
                    interactionLi.addEventListener('click', () => {{
                        addNewArrow(type, svgX, svgY);
                        menu.remove();
                    }});
                    interactionSubmenu.appendChild(interactionLi);
                }};
                createInteractionItem('arrow', 'arrow');
                createInteractionItem('inhibition', 'inhibition');
                createInteractionItem('circle', 'circle', {{ label: 'Circle' }});
                createInteractionItem('binding', 'binding', {{ label: 'Binding' }});
                createInteractionItem('cleavage', 'cleavage', {{ label: 'Cleavage' }});
                createInteractionItem('line', 'line');
                createInteractionItem('arrow', 'dashed_arrow', {{ dashed: true, label: 'Dashed Arrow' }});
                createInteractionItem('inhibition', 'dashed_inhibition', {{ dashed: true, label: 'Dashed Inhibitor Line' }});
                createInteractionItem('circle', 'dashed_circle', {{ dashed: true, label: 'Dashed Circle' }});
                createInteractionItem('binding', 'dashed_binding', {{ dashed: true, label: 'Dashed Binding' }});
                createInteractionItem('cleavage', 'dashed_cleavage', {{ dashed: true, label: 'Dashed Cleavage' }});
                createInteractionItem('line', 'dashed_line', {{ dashed: true, label: 'Dashed Line' }});
                liAddInteraction.appendChild(interactionSubmenu);
                liAddInteraction.addEventListener('mouseenter', () => {{ interactionSubmenu.style.display = 'block'; }});
                liAddInteraction.addEventListener('mouseleave', () => {{ interactionSubmenu.style.display = 'none'; }});
                const liAddShape = document.createElement('li');
                liAddShape.textContent = 'Add Shape';
                liAddShape.style.padding = '4px 8px';
                liAddShape.style.cursor = 'pointer';
                liAddShape.style.position = 'relative';
                const shapeSub = document.createElement('ul');
                shapeSub.style.position = 'absolute';
                shapeSub.style.left = '100%';
                shapeSub.style.top = '0';
                shapeSub.style.backgroundColor = 'white';
                shapeSub.style.border = '1px solid #ccc';
                shapeSub.style.padding = '4px';
                shapeSub.style.margin = '0';
                shapeSub.style.display = 'none';
                shapeSub.style.listStyle = 'none';
                const makeShapeItem = (type, radius) => {{
                    const li = document.createElement('li');
                    li.style.padding = '4px 6px';
                    li.style.cursor = 'pointer';
                    const icon = document.createElement('div');
                    if (type === 'bracket') {{
                        icon.style.width = '24px';
                        icon.style.height = '18px';
                        icon.style.border = 'none';
                        icon.style.background = 'transparent';
                        icon.style.position = 'relative';
                        const topLine = document.createElement('div');
                        topLine.style.position = 'absolute';
                        topLine.style.left = '2px';
                        topLine.style.top = '1px';
                        topLine.style.width = '18px';
                        topLine.style.height = '2px';
                        topLine.style.background = '#444';
                        const rightLine = document.createElement('div');
                        rightLine.style.position = 'absolute';
                        rightLine.style.left = '18px';
                        rightLine.style.top = '1px';
                        rightLine.style.width = '2px';
                        rightLine.style.height = '16px';
                        rightLine.style.background = '#444';
                        const bottomLine = document.createElement('div');
                        bottomLine.style.position = 'absolute';
                        bottomLine.style.left = '2px';
                        bottomLine.style.top = '15px';
                        bottomLine.style.width = '18px';
                        bottomLine.style.height = '2px';
                        bottomLine.style.background = '#444';
                        icon.appendChild(topLine);
                        icon.appendChild(rightLine);
                        icon.appendChild(bottomLine);
                    }} else {{
                        icon.style.width = type === 'circle' ? '22px' : '24px';
                        icon.style.height = type === 'circle' ? '22px' : '18px';
                        icon.style.border = '2px solid #444';
                        icon.style.background = '#f5f5f5';
                        icon.style.borderRadius = radius;
                    }}
                    li.appendChild(icon);
                    li.addEventListener('click', () => {{
                        addNewShape(type, svgX, svgY);
                        menu.remove();
                    }});
                    shapeSub.appendChild(li);
                }};
                makeShapeItem('square', '2px');
                makeShapeItem('rounded', '10px');
                makeShapeItem('circle', '50%');
                makeShapeItem('bracket', '0');
                liAddShape.appendChild(shapeSub);
                liAddShape.addEventListener('mouseenter', () => {{ shapeSub.style.display = 'block'; }});
                liAddShape.addEventListener('mouseleave', () => {{ shapeSub.style.display = 'none'; }});
                ul.appendChild(liAddShape);
                const liAddProtbox = document.createElement('li');
                liAddProtbox.textContent = 'Add Protbox';
                liAddProtbox.style.padding = '4px 8px';
                liAddProtbox.style.cursor = 'pointer';
                liAddProtbox.style.position = 'relative';
                const protboxSubmenu = document.createElement('div');
                protboxSubmenu.style.position = 'absolute';
                protboxSubmenu.style.left = '100%';
                protboxSubmenu.style.top = '0';
                protboxSubmenu.style.backgroundColor = 'white';
                protboxSubmenu.style.border = '1px solid #ccc';
                protboxSubmenu.style.padding = '8px';
                protboxSubmenu.style.margin = '0';
                protboxSubmenu.style.display = 'none';
                protboxSubmenu.style.width = '260px';
                protboxSubmenu.style.boxShadow = '0 2px 6px rgba(0,0,0,0.15)';
                protboxSubmenu.classList.add('context-submenu');
                const searchInput = document.createElement('input');
                searchInput.type = 'text';
                searchInput.placeholder = 'Regex UniProt or gene symbol';
                searchInput.style.width = '100%';
                searchInput.style.boxSizing = 'border-box';
                searchInput.style.padding = '4px 6px';
                const statusRow = document.createElement('div');
                statusRow.style.fontSize = '11px';
                statusRow.style.marginTop = '6px';
                statusRow.style.color = '#666';
                const resultsList = document.createElement('ul');
                resultsList.style.listStyle = 'none';
                resultsList.style.margin = '6px 0 0 0';
                resultsList.style.padding = '0';
                resultsList.style.maxHeight = '200px';
                resultsList.style.overflowY = 'auto';
                resultsList.style.borderTop = '1px solid #eee';
                statusRow.textContent = proteinSearchIndex.length ? 'Type a regex to search proteins.' : 'Protein catalogue unavailable.';
                const stopEvent = (evt) => {{
                    evt.stopPropagation();
                    evt.stopImmediatePropagation();
                }};
                ['click', 'mousedown', 'mouseup', 'keydown', 'keyup', 'keypress'].forEach(evtName => {{
                    searchInput.addEventListener(evtName, stopEvent);
                }});
                protboxSubmenu.addEventListener('click', stopEvent);
                protboxSubmenu.addEventListener('mousedown', stopEvent);
                const updateProtboxResults = async () => {{
                    resultsList.innerHTML = '';
                    if (!catalogEndpoint && !proteinSearchIndex.length) {{
                        statusRow.textContent = 'Protein catalogue unavailable.';
                        return;
                    }}
                    const query = searchInput.value.trim();
                    if (!query) {{
                        statusRow.textContent = 'Type a regex to search proteins.';
                        return;
                    }}
                    const payload = (await Promise.resolve(searchProteinCatalog(query, 40))) || {{}};
                    if (searchInput.value.trim() !== query) return;  // a newer search is running
                    resultsList.innerHTML = '';
                    if (payload.error) {{
                        statusRow.textContent = payload.error;
                        return;
                    }}
                    const matches = Array.isArray(payload.results) ? payload.results : [];
                    if (!matches.length) {{
                        statusRow.textContent = 'No proteins matched.';
                        return;
                    }}
                    statusRow.textContent = `Showing ${{matches.length}} result${{matches.length === 1 ? '' : 's'}}`;
                    matches.forEach(entry => {{
                        const item = document.createElement('li');
                        item.style.display = 'flex';
                        item.style.alignItems = 'center';
                        item.style.gap = '6px';
                        item.style.padding = '4px 6px';
                        item.style.cursor = 'pointer';
                        const swatch = document.createElement('span');
                        swatch.style.display = 'inline-block';
                        swatch.style.width = '10px';
                        swatch.style.height = '10px';
                        swatch.style.border = '1px solid #ccc';
                        swatch.style.backgroundColor = entry.color || '#ccc';
                        const labelSpan = document.createElement('span');
                        labelSpan.textContent = `${{entry.uniprot}} - ${{entry.geneSymbol}}`;
                        item.appendChild(swatch);
                        item.appendChild(labelSpan);
                        item.addEventListener('mouseenter', () => {{ item.style.backgroundColor = '#eef'; }});
                        item.addEventListener('mouseleave', () => {{ item.style.backgroundColor = 'transparent'; }});
                        item.addEventListener('click', async (evt) => {{
                            evt.stopPropagation();
                            menu.remove();
                            try {{
                                await prefetchProteinRecords([entry.uniprot]);
                            }} catch (err) {{
                                console.warn('m3: could not load protein', entry.uniprot, err);
                                alert('Could not load ' + entry.uniprot + '. Please try again.');
                                return;
                            }}
                            createProtboxAtPosition(entry.uniprot, svgX, svgY);
                        }});
                        resultsList.appendChild(item);
                    }});
                }};
                searchInput.addEventListener('input', updateProtboxResults);
                searchInput.addEventListener('focus', () => {{
                    if (searchInput.value.trim()) {{
                        updateProtboxResults();
                    }}
                }});
                protboxSubmenu.appendChild(searchInput);
                protboxSubmenu.appendChild(statusRow);
                protboxSubmenu.appendChild(resultsList);
                liAddProtbox.appendChild(protboxSubmenu);
                liAddProtbox.addEventListener('mouseenter', () => {{
                    protboxSubmenu.style.display = 'block';
                }});
                liAddProtbox.addEventListener('mouseleave', (evt) => {{
                    if (!liAddProtbox.contains(evt.relatedTarget)) {{
                        protboxSubmenu.style.display = 'none';
                    }}
                }});
                const liFigureKey = document.createElement('li');
                liFigureKey.textContent = 'Add Legend';
                liFigureKey.style.padding = '4px 8px';
                liFigureKey.style.cursor = 'pointer';
                liFigureKey.style.position = 'relative';
                const figureKeySubmenu = document.createElement('ul');
                figureKeySubmenu.style.position = 'absolute';
                figureKeySubmenu.style.left = '100%';
                figureKeySubmenu.style.top = '0';
                figureKeySubmenu.style.backgroundColor = 'white';
                figureKeySubmenu.style.border = '1px solid #ccc';
                figureKeySubmenu.style.padding = '0';
                figureKeySubmenu.style.margin = '0';
                figureKeySubmenu.style.display = 'none';
                figureKeySubmenu.style.listStyle = 'none';
                const addKeyOption = (label, orientation) => {{
                    const li = document.createElement('li');
                    li.textContent = label;
                    li.style.padding = '4px 8px';
                    li.style.cursor = 'pointer';
                    li.addEventListener('click', () => {{
                        createFigureKey(orientation, svgX, svgY);
                        menu.remove();
                    }});
                    figureKeySubmenu.appendChild(li);
                }};
                addKeyOption('Horizontal', 'horizontal');
                addKeyOption('Vertical', 'vertical');
                liFigureKey.appendChild(figureKeySubmenu);
                liFigureKey.addEventListener('mouseenter', () => {{ figureKeySubmenu.style.display = 'block'; }});
                liFigureKey.addEventListener('mouseleave', () => {{ figureKeySubmenu.style.display = 'none'; }});
                // Append items in desired order
                ul.appendChild(liAddProtbox);
                ul.appendChild(liAddInteraction);
                ul.appendChild(liAddShape);
                ul.appendChild(liAddText);
                ul.appendChild(liFigureKey);
                menu.appendChild(ul);
                container.appendChild(menu);
                const removeMenu = () => {{
                    if (menu.parentNode) menu.remove();
                    document.removeEventListener('click', removeMenu);
                }};
                document.addEventListener('click', removeMenu);
            }});
            const addNewTextBox = (svgX, svgY) => {{
                const tb = {{
                    text_id: Date.now(),
                    x: svgX,
                    y: svgY,
                    width: 180,
                    height: 80,
                    bgcolor: 'transparent',
                    fgcolor: '#000000',
                    border_color: 'transparent',
                    label: '',
                    html: '',
                    text_style: baseTextStyle()
                }};
                ensureTextClientId(tb, textBlocks.length);
                textBlocks.push(tb);
                renderTextBox(tb, textBlocks.length - 1, {{ recordHistory: true, startEditing: true }});
                Shiny?.setInputValue('add_text_box', {{ text_block: tb }}, {{ priority: 'event' }});
            }};
            const addNewShape = (shapeType, svgX, svgY) => {{
                const tb = {{
                    text_id: Date.now(),
                    x: svgX,
                    y: svgY,
                    width: 120,
                    height: 80,
                    bgcolor: '#f5f5f5',
                    fgcolor: '#000000',
                    border_color: '#000000',
                    border_width: 1,
                    label: '',
                    html: '',
                    shape_type: shapeType,
                    text_style: baseTextStyle()
                }};
                ensureTextClientId(tb, textBlocks.length);
                textBlocks.push(tb);
                renderTextBox(tb, textBlocks.length - 1, {{ recordHistory: true, startEditing: false }});
                Shiny?.setInputValue('add_text_box', {{ text_block: tb }}, {{ priority: 'event' }});
            }};
            const createArrowFromSnapshot = (snapshot, options = {{}}) => {{
                const clone = normalizeClipboardArrowSnapshot(snapshot);
                if (!clone) return null;
                const offsetX = Number(options.offsetX || 0);
                const offsetY = Number(options.offsetY || 0);
                clone.x1 = Number(clone.x1 || 0) + offsetX;
                clone.y1 = Number(clone.y1 || 0) + offsetY;
                clone.x2 = Number(clone.x2 || 0) + offsetX;
                clone.y2 = Number(clone.y2 || 0) + offsetY;
                if (Array.isArray(clone.control_points) && clone.control_points.length) {{
                    clone.control_points = clone.control_points.map((point) => {{
                        return {{
                            x: Number(point?.x || 0) + offsetX,
                            y: Number(point?.y || 0) + offsetY,
                        }};
                    }});
                }}
                arrows.push(clone);
                drawArrows([clone], {{ force: true }});
                rebuildAttachmentsIndex();
                const idx = arrows.length - 1;
                const arrowId = arrowIdFromIndex(idx);
                updateAttachedArrows(arrowId, 'start');
                updateAttachedArrows(arrowId, 'end');
                if (mkHistory) {{
                    const snapshotCopy = cloneData(clone);
                    const entry = {{
                        kind: 'arrow-create',
                        arrowId,
                        index: idx,
                        snapshot: snapshotCopy
                    }};
                    entry.handlers = {{
                        undo: () => mkHistory.runWithoutRecording(() => {{
                            deleteArrowById(entry.arrowId, {{ silent: true }});
                            rebuildAttachmentsIndex();
                        }}),
                        redo: () => mkHistory.runWithoutRecording(() => {{
                            if (typeof entry.index === 'number' && entry.index >= arrows.length) {{
                                while (arrows.length <= entry.index) arrows.push(null);
                            }}
                            const clone = cloneData(entry.snapshot);
                            arrows[entry.index] = clone;
                            drawArrows([clone], {{ force: true }});
                            rebuildAttachmentsIndex();
                            const aid = arrowIdFromIndex(entry.index);
                            updateAttachedArrows(aid, 'start');
                            updateAttachedArrows(aid, 'end');
                        }})
                    }};
                    mkHistory.recordAction(entry);
                }}
                if (options.sync !== false) {{
                    const payload = buildArrowInputPayload(clone);
                    if (payload) {{
                        Shiny?.setInputValue('add_arrow', payload, {{ priority: 'event' }});
                    }}
                }}
                return arrowId;
            }};
            const pasteArrowsFromClipboard = () => {{
                if (!Array.isArray(arrowClipboard) || !arrowClipboard.length) return [];
                setArrowPlacementMode(null);
                arrowClipboardPasteCount += 1;
                const offset = ARROW_CLIPBOARD_PASTE_OFFSET * arrowClipboardPasteCount;
                const createdIds = arrowClipboard
                    .map((snapshot) => createArrowFromSnapshot(snapshot, {{ offsetX: offset, offsetY: offset }}))
                    .filter(Boolean);
                if (!createdIds.length) return [];
                deselectElement();
                createdIds.forEach((arrowId, idx) => {{
                    const target = draw.findOne(`[data-id="${{arrowId}}"]`);
                    if (target) {{
                        selectElement(target, 'arrow', arrowId, null, {{ additive: idx > 0 }});
                    }}
                }});
                return createdIds;
            }};
            const createStandaloneArrow = (type, x1, y1, x2, y2) => {{
                return createArrowFromSnapshot({{ line: type, x1, y1, x2, y2 }});
            }};
            const addNewArrow = (type, svgX, svgY) => {{
                return createStandaloneArrow(type, svgX - 20, svgY, svgX + 20, svgY);
            }};
            // One row per (pathway keyword, drawn edge type) for the edge-type legend sticker.
            // Edges added by hand, or loaded without a keyword, are listed under their type's name.
            const getEdgeLegendEntries = () => {{
                const typeNames = {{ arrow: 'Arrow', inhibition: 'Inhibitor', circle: 'Circle', binding: 'Binding', cleavage: 'Cleavage', line: 'Line' }};
                const seen = new Set();
                const entries = [];
                pathwayEdgeLegendEntries.forEach((entry) => {{
                    if (!entry) return;
                    const key = `${{String(entry.label).toLowerCase()}}|${{entry.line}}`;
                    if (seen.has(key)) return;
                    seen.add(key);
                    entries.push({{ line: entry.line, label: entry.label }});
                }});
                (arrows || []).forEach((arrow) => {{
                    // An empty keyword marks a drawing piece, such as the plain half of a WikiPathways elbow connector.
                    if (!arrow || arrow.keyword === '') return;
                    const base = getArrowBaseType(arrow);
                    if (!typeNames[base]) return;
                    const dashed = String(arrow.line || '').startsWith('dashed_') || arrow.dashed === true;
                    const line = (dashed ? 'dashed_' : '') + base;
                    const label = String(arrow.keyword || '').trim() || ((dashed ? 'Dashed ' : '') + typeNames[base]);
                    const key = `${{label.toLowerCase()}}|${{line}}`;
                    if (seen.has(key)) return;
                    seen.add(key);
                    entries.push({{ line, label }});
                }});
                return entries;
            }};
            Object.assign(viewerControlApi, {{
                getSelectedLegend: () => {{
                    if (selectedType !== 'figure-key' || !selectedId) return null;
                    const group = elementGroups[selectedId]?.[0]?.element;
                    const templateId = group?.node?.getAttribute('data-legend-template');
                    if (!templateId) return null;
                    let labels = {{}};
                    try {{ labels = JSON.parse(group.node.getAttribute('data-legend-labels') || '{{}}'); }} catch (_) {{}}
                    return {{templateId, labels, source: group.node.getAttribute('data-legend-source') || 'fill'}};
                }},
                updateSelectedLegend: (spec) => {{
                    if (selectedType !== 'figure-key' || !selectedId || !spec) return false;
                    const group = elementGroups[selectedId]?.[0]?.element;
                    if (!group?.node || group.node.getAttribute('data-legend-template') !== spec.templateId) return false;
                    const image = group.node.querySelector('image');
                    const markup = window.mkLegendMenu?.render(spec.templateId, spec.labels || {{}},
                        {{gradientStops: gradientConfig.stops, outlineStops: gradientConfig.outlineStops}}, spec.source || 'fill');
                    if (!markup) return false;
                    if (!image && !String(spec.templateId).includes('_grad_template')) return false;
                    const beforeHref = image?.getAttribute('href') || '';
                    const beforeLabels = group.node.getAttribute('data-legend-labels') || '{{}}';
                    const afterHref = 'data:image/svg+xml;charset=utf-8,' + encodeURIComponent(markup);
                    const afterLabels = JSON.stringify(spec.labels || {{}});
                    const apply = (href, labels) => {{
                        if (image) image.setAttribute('href', href);
                        else {{
                            let captions = {{}};
                            try {{ captions = JSON.parse(labels); }} catch (_) {{}}
                            group.node.querySelectorAll('[data-legend-caption]').forEach((node) => {{
                                node.textContent = String(captions[node.getAttribute('data-legend-caption')] || '');
                            }});
                        }}
                        group.node.setAttribute('data-legend-labels', labels);
                    }};
                    apply(afterHref, afterLabels);
                    mkHistory?.recordAction({{kind:'legend-text', handlers: {{
                        undo: () => mkHistory.runWithoutRecording(() => apply(beforeHref, beforeLabels)),
                        redo: () => mkHistory.runWithoutRecording(() => apply(afterHref, afterLabels))
                    }}}});
                    return true;
                }},
                getLegendContext: () => {{
                    const ptmContext = pickSettingValue('legend_ptm_context', {{}}) || {{}};
                    const threshold = Number(pickSettingValue('significance_threshold', 0.05));
                    const cutoff = Number(pickSettingValue('significance_fold_cutoff', 1));
                    const isNumeric = pickSettingValue('significance_source', 'p_q') === 'p_q';
                    const criteria = isNumeric
                        ? `Adjusted p-value ≤${{Number.isFinite(threshold) ? threshold : 0.05}}` +
                          (pickSettingValue('significance_fold_cutoff_enabled', false) ? ` and absolute FC ≥${{Number.isFinite(cutoff) ? cutoff : 1}}` : '')
                        : 'Significance flag is true';
                    return {{ comparisons: pickSettingValue('legend_protein_comparisons', comparisonNames),
                        ptmComparisons: Array.isArray(ptmContext.comparisons) ? ptmContext.comparisons : [],
                        ptmShapes: Array.isArray(ptmContext.shapes) ? ptmContext.shapes : [],
                        multiComparison: temporalModeEnabled(),
                        multiProteinBadges: overlayState.multiProteins === true,
                        edgeLegendEntries: getEdgeLegendEntries(),
                        wikiMetaboliteShapes: [...new Set((compounds || []).map(compound => compound && (compound.original_wiki_shape === 'rectangle' ? 'roundedrectangle' : compound.original_wiki_shape)).filter(Boolean))],
                        ptmOverflowMarkers: Array.from(draw.node.querySelectorAll('[data-type="ptm-overflow-indicator"]'))
                            .some(marker => marker.style.display !== 'none' && marker.getAttribute('display') !== 'none'),
                        pathwaySource: pickSettingValue('pathway_id', '') ? String(pickSettingValue('pathway_source', '')).toLowerCase() : '',
                        inputLayout: String(pickSettingValue('input_layout', 'basic') || 'basic'),
                        significance: criteria,
                        ptmNames: pickSettingValue('legend_ptm_names', {{}}),
                        gradientStops: gradientConfig.stops, outlineStops: gradientConfig.outlineStops,
                        outlineSeparate: !pickSettingValue('outline_use_node_gradient', true) }};
                }},
                searchObjects: (query, limit = 40) => searchObjectCatalog(query, limit),
                searchProteins: (query, limit = 40) => searchProteinCatalog(query, limit),
                addProtbox: (uniprot) => {{
                    if (!uniprot) return false;
                    setArrowPlacementMode(null);
                    const center = getViewportCenter();
                    if (catalogEndpoint && !proteinData[uniprot] && !proteinCatalog[uniprot]) {{
                        // Not on this pathway: fetch its record from the session first.
                        return prefetchProteinRecords([uniprot]).then(() => {{
                            createProtboxAtPosition(uniprot, center.x, center.y);
                            return true;
                        }}).catch((err) => {{
                            console.warn('m3: could not load protein', uniprot, err);
                            alert('Could not load ' + uniprot + '. Please try again.');
                            return false;
                        }});
                    }}
                    createProtboxAtPosition(uniprot, center.x, center.y);
                    return true;
                }},
                addCompound: (hmdbId) => {{
                    if (!hmdbId) return false;
                    setArrowPlacementMode(null);
                    const center = getViewportCenter();
                    createCompoundAtPosition(hmdbId, center.x, center.y);
                    return true;
                }},
                addArrow: (type = 'arrow') => {{
                    setArrowPlacementMode(arrowPlacementMode === String(type || 'arrow') ? null : String(type || 'arrow'));
                    return true;
                }},
                addShape: (shapeType = 'square') => {{
                    setArrowPlacementMode(null);
                    const center = getViewportCenter();
                    addNewShape(shapeType, center.x, center.y);
                    return true;
                }},
                addText: () => {{
                    setArrowPlacementMode(null);
                    const center = getViewportCenter();
                    addNewTextBox(center.x, center.y);
                    return true;
                }},
                addLegend: (orientation = 'vertical') => {{
                    setArrowPlacementMode(null);
                    const center = getViewportCenter();
                    createFigureKey(orientation, center.x, center.y);
                    return true;
                }},
                addLegendCard: () => {{
                    setArrowPlacementMode(null);
                    const center = getViewportCenter();
                    const group = createLegendCard(center.x, center.y);
                    if (group) selectElement(group, 'figure-key', group.attr('data-id'));
                    return !!group;
                }},
                syncCanvasSize: () => {{
                    syncSvgCanvasSize();
                    return true;
                }},
                refreshLayout: () => {{
                    if (!rootContainer || !rootContainer.isConnected || rootContainer.getClientRects().length === 0) {{
                        return false;
                    }}
                    syncSvgCanvasSize();
                    applyBackgroundPreview();
                    applyViewerOverlayState();
                    return true;
                }},
                getViewportCenter: () => Object.assign({{}}, getViewportCenter()),
                undo: () => {{
                    mkHistory?.undo();
                    return mkHistory?.getState ? mkHistory.getState() : {{ canUndo: false, canRedo: false }};
                }},
                redo: () => {{
                    mkHistory?.redo();
                    return mkHistory?.getState ? mkHistory.getState() : {{ canUndo: false, canRedo: false }};
                }},
                getHistoryState: () => (mkHistory?.getState ? mkHistory.getState() : {{ canUndo: false, canRedo: false }}),
                deleteSelected: () => {{
                    deleteSelectedElement();
                    return Object.assign({{ canDelete: canDeleteSelection(), type: selectedType || '', id: selectedId || '' }}, getSelectionInteractionState());
                }},
                getSelectionState: () => (Object.assign({{ canDelete: canDeleteSelection(), type: selectedType || '', id: selectedId || '' }}, getSelectionInteractionState())),
                autoConnectEdges: () => (autoConnectSelectedProtboxes ? autoConnectSelectedProtboxes() : 0),
                autoConnectShortestEdges: () => (autoConnectSelectedProtboxesShortest ? autoConnectSelectedProtboxesShortest() : 0),
                cycleSelectedEdgeType: () => {{
                    const arrowId = resolveSelectedArrowActionId();
                    return arrowId ? cycleTypeForArrowId(arrowId) : null;
                }},
                toggleSelectedEdgeDash: () => {{
                    const arrowId = resolveSelectedArrowActionId();
                    return arrowId ? toggleDashForArrowId(arrowId) : null;
                }},
                flipSelectedEdgeDirection: () => {{
                    const arrowId = resolveSelectedArrowActionId();
                    return arrowId ? flipArrowId(arrowId) : null;
                }},
                getArrowPlacementMode: () => (arrowPlacementMode || ''),
                setMouseMode: (mode = 'drag') => {{
                    setArrowPlacementMode(null);
                    mouseMode = mode === 'selection' ? 'selection' : 'drag';
                    emitMouseModeState();
                    return mouseMode;
                }},
                getMouseMode: () => mouseMode,
                setProtboxSnapEnabled: (enabled = true) => {{
                    protboxSnapEnabled = !!enabled;
                    emitSnapState();
                    return {{
                        protboxSnap: !!protboxSnapEnabled,
                        protboxAlign: !!protboxAlignmentSnapEnabled,
                        arrowSnap: !!arrowSideSnapEnabled
                    }};
                }},
                getProtboxSnapEnabled: () => !!protboxSnapEnabled,
                setProtboxAlignEnabled: (enabled = true) => {{
                    protboxAlignmentSnapEnabled = !!enabled;
                    emitSnapState();
                    return {{
                        protboxSnap: !!protboxSnapEnabled,
                        protboxAlign: !!protboxAlignmentSnapEnabled,
                        arrowSnap: !!arrowSideSnapEnabled
                    }};
                }},
                getProtboxAlignEnabled: () => !!protboxAlignmentSnapEnabled,
                setArrowSnapEnabled: (enabled = true) => {{
                    arrowSideSnapEnabled = !!enabled;
                    refreshArrowSideHandleVisibility();
                    emitSnapState();
                    return {{
                        protboxSnap: !!protboxSnapEnabled,
                        protboxAlign: !!protboxAlignmentSnapEnabled,
                        arrowSnap: !!arrowSideSnapEnabled
                    }};
                }},
                getArrowSnapEnabled: () => !!arrowSideSnapEnabled,
                getSnapState: () => ({{
                    protboxSnap: !!protboxSnapEnabled,
                    protboxAlign: !!protboxAlignmentSnapEnabled,
                    arrowSnap: !!arrowSideSnapEnabled
                }})
            }});
            emitMouseModeState();
            emitSelectionState();
            emitSnapState();
            applyViewerOverlayState();
            syncSvgCanvasSize();
        }}
        // Expose initializeSvg for manual invocation from the browser console for debugging
        try {{
            window.initializeSvg = initializeSvg;
            console.log('m3: initializeSvg exposed');
        }} catch (e) {{
            console.log('m3: could not expose initializeSvg', e);
        }}
        console.log('m3: scheduling initializeSvg');
        {{
            // Other pathway tabs can replace the page-wide function and root
            // before this delayed initialization runs. Keep this render tied
            // to the canvas that scheduled it.
            const scheduledRoot = rootContainer;
            const scheduledSelector = '[data-mk-viewer-instance="{viewer_instance_id}"]';
            const scheduledInit = initializeSvg;
            const safeInit = function() {{
                const targetRoot = document.querySelector(scheduledSelector) || scheduledRoot;
                if (!targetRoot || !targetRoot.isConnected) return;
                rootContainer = targetRoot;
                try {{
                    scheduledInit();
                }} catch (err) {{
                    console.error('m3: initializeSvg failed', err);
                    const dbg = targetRoot.querySelector('#debug_json');
                    if (dbg) dbg.textContent = 'Client init error: ' + (err?.message || err);
                    Shiny?.setInputValue('client_error', {{ label: 'initializeSvg', message: err?.message || String(err), stack: err?.stack || null, time: Date.now() }}, {{ priority: 'event' }});
                }}
            }};
            window.__mkSafeInit = safeInit;
            // Increase delay slightly to allow assets to load
            setTimeout(safeInit, 1500);
        }}
    }})();
        </script>
    """
    return ui.div(
        ui.div(
            "",
            style="color: #666; fontSize: 12px; margin-bottom: 10px; padding: 5px; background-color: #f0f0f0; border-radius: 3px;"
        ),
        ui.div(
            ui.span("Comparisons: ", style="font-weight: 600; margin-right: 8px;"),
            *[ui.span(f"{idx}. {name}", style="margin-right: 14px; white-space: nowrap;", **{"data-comparison-name": name}) for idx, name in enumerate(comparison_names, 1)],
            style="display: flex; flex-wrap: wrap; gap: 4px 8px; align-items: center; padding: 7px 10px; background: #f8fafc; border-bottom: 1px solid #dbe3ef; color: #334155; font-size: 12px;",
            **{"data-comparison-legend": "1"},
        ) if settings.get('temporal_mode', False) and comparison_names else ui.div(),
        ui.HTML(f'''
            <div id="svgCanvas" style="width: {canvas_width_style}; height: {canvas_height_style}; background-color: white; position: relative; max-width: 100%;" tabindex="0">
                <div class="canvas-controls" style="display: none;">
                    <button id="reset-view" class="svg-control-btn" title="Reset View">
                        <i class="fa fa-search"></i>
                    </button>
                </div>
            </div>
        '''),
        ui.HTML(data_script + catalog_script + metabolite_catalog_script + svg_js),
        class_="svg-container",
        **{"data-mk-viewer-instance": viewer_instance_id},
        **{"style": f"position: relative; width: {container_width_style}; height: {container_height_style}; overflow: auto; background-color: #f9f9f9; border: 1px solid #ccc; max-width: 100%;"}
    )

app_ui = ui.page_fluid(
    ui.head_content(
        ui.HTML("""
            <meta name="viewport" content="width=device-width, initial-scale=1.0">
            <link rel="stylesheet" href="https://cdnjs.cloudflare.com/ajax/libs/font-awesome/5.15.4/css/all.min.css">
            <style>
                body {{ font-family: Arial, sans-serif; margin: 20px; }}
                .svg-container {{ border: 1px solid #ccc; padding: 10px; background-color: #f9f9f9; position: relative; overflow: auto; }}
                #svgCanvas {{ background-color: white; display: block; position: relative; outline: none !important; }}
                #svgCanvas:focus, #svgCanvas:focus-visible {{ outline: none !important; box-shadow: none !important; }}
                #svgCanvas svg {{ width: 100%; height: 100%; display: block; position: absolute; top: 0; left: 0; }}
                .canvas-controls {{
                    position: absolute;
                    right: 10px;
                    bottom: 10px;
                    display: flex;
                    gap: 6px;
                }}
                .svg-control-btn {{
                    background-color: #fff;
                    border: 1px solid #ccc;
                    border-radius: 4px;
                    width: 32px;
                    height: 32px;
                    display: flex;
                    align-items: center;
                    justify-content: center;
                    cursor: pointer;
                    box-shadow: 0 2px 4px rgba(0,0,0,0.1);
                }}
                .svg-control-btn:disabled {{
                    opacity: 0.45;
                    cursor: default;
                }}
                .svg-control-btn:hover:not(:disabled) {{
                    background-color: #f0f0f0;
                }}
                .mk-text-editor {{
                    width: 100%;
                    height: 100%;
                    box-sizing: border-box;
                    padding: 6px;
                    white-space: pre-wrap;
                    word-break: break-word;
                    outline: none;
                    overflow: hidden;
                    color: #000;
                    font-family: Arial, sans-serif;
                    font-size: 14px;
                }}
                .mk-text-editor:focus {{
                    outline: 2px solid #2c7be5;
                }}
                .text-context-menu {{
                    background: #fff;
                    border: 1px solid #ccc;
                    box-shadow: 0 4px 10px rgba(0,0,0,0.12);
                    padding: 6px;
                    border-radius: 4px;
                    display: grid;
                    gap: 4px;
                    min-width: 200px;
                    z-index: 1200;
                    font-size: 12px;
                }}
                .text-context-menu label {{
                    display: flex;
                    align-items: center;
                    gap: 6px;
                    font-size: 11px;
                    color: #444;
                }}
                .text-context-menu input[type="color"],
                .text-context-menu select {{
                    flex: 1;
                }}
                .text-context-menu .text-toggle-row {{
                    display: flex;
                    gap: 4px;
                }}
                .text-context-menu .text-toggle-row button {{
                    flex: 1;
                    padding: 4px 6px;
                    border: 1px solid #ccc;
                    background: #f8f8f8;
                    cursor: pointer;
                    border-radius: 4px;
                    font-size: 12px;
                }}
                .text-context-menu {{
                    overflow: visible;
                }}
                .text-context-menu .text-toggle-row button.active {{
                    background: #e6f0ff;
                    border-color: #2c7be5;
                    color: #174ea6;
                }}
                /* Compact context menus */
                .context-menu, .group-context-menu {{
                    font-family: Arial, sans-serif;
                    font-size: 12px;
                    padding: 2px 0 !important;
                }}
                .context-menu ul, .group-context-menu ul {{
                    padding: 0 !important;
                    margin: 0 !important;
                }}
                .context-menu li, .group-context-menu li,
                .context-menu div, .group-context-menu div {{
                    padding: 4px 8px !important;
                    line-height: 1.2;
                }}
                .text-menu-item {{
                    position: relative;
                    width: 100%;
                }}
                .text-menu-label {{
                    width: 100%;
                    text-align: left;
                    padding: 5px 8px;
                    border: 1px solid #ccc;
                    background: #f8f8f8;
                    cursor: pointer;
                    border-radius: 4px;
                    font-size: 11px;
                }}
                .text-menu-label:hover {{
                    background: #e8f0ff;
                    border-color: #bcd0f7;
                }}
                .text-submenu {{
                    position: absolute;
                    left: 100%;
                    top: 0;
                    background: #fff;
                    border: 1px solid #ccc;
                    box-shadow: 0 3px 8px rgba(0,0,0,0.12);
                    padding: 6px;
                    border-radius: 4px;
                    display: none;
                    z-index: 4001;
                    min-width: 140px;
                }}
                .text-menu-item.open > .text-submenu {{
                    display: block;
                }}
                .text-submenu button {{
                    display: block;
                    width: 100%;
                    padding: 4px 6px;
                    margin: 2px 0;
                    border: 1px solid #ddd;
                    background: #f8f8f8;
                    cursor: pointer;
                    font-size: 11px;
                    text-align: left;
                }}
                .text-submenu button:hover {{
                    background: #e8f0ff;
                    border-color: #bcd0f7;
                }}
                .text-submenu .color-row {{
                    display: flex;
                    align-items: center;
                    gap: 6px;
                    margin-bottom: 6px;
                }}
                .text-submenu .color-row input[type="text"] {{
                    width: 90px;
                    padding: 3px 4px;
                    border: 1px solid #ccc;
                    border-radius: 3px;
                    font-size: 11px;
                }}
                .text-resize-handle {{
                    fill: #fff;
                    stroke: #ff4d4f;
                    stroke-width: 1;
                    cursor: pointer;
                }}
            </style>
        """)
    ),
    ui.navset_tab(
        ui.nav_panel("Pathway", ui.div(), value="pathway"),
        ui.nav_panel("Import Data", ui.div("Import data page (coming soon)."), value="import"),
        ui.nav_panel("Custom", ui.div(), value="custom"),
        id="page_selector",
        selected="pathway",
    ),
    ui.panel_conditional(
        "input.page_selector != 'import'",
        ui.TagList(
            ui.h2(ui.output_text("page_title")),
            ui.output_ui("pathway_plot"),
            ui.output_text("debug_json"),
            ui.input_action_button("save_json", "Save Changes to JSON")
        )
    )
)


def server(input, output, session):
    json_data_reactive = reactive.Value(None)
    active_page = reactive.Value("pathway")
    pathway_json = reactive.Value(None)
    custom_json = reactive.Value(None)

    def _extract_catalog_info(data):
        if not data:
            return None
        catalog = data.get('_global_protein_catalog')
        if catalog:
            return catalog
        env_path = os.environ.get('GLOBAL_PROTEIN_CATALOG_PATH')
        if env_path:
            return {'path': env_path}
        return None

    def _set_active_json(data):
        json_data_reactive.set(data)
        page = active_page.get()
        if page == "custom":
            custom_json.set(data)
        elif page == "pathway":
            pathway_json.set(data)

    def _ensure_custom_state():
        data = custom_json.get()
        if data is None:
            catalog_info = _extract_catalog_info(pathway_json.get() or json_data_reactive.get())
            data = _build_blank_canvas(catalog_info)
            custom_json.set(data)
        _set_active_json(_clone_json(data))

    def _find_protbox_entry(json_data, protbox_id):
        if not json_data or protbox_id is None:
            return None
        target = str(protbox_id)
        for pb in json_data.get('protbox_data', []):
            if str(pb.get('protbox_id')) == target:
                if not isinstance(pb.get('ptm_overrides'), dict):
                    pb['ptm_overrides'] = {}
                return pb
        return None

    def _update_ptm_override(json_data, protbox_id, uniprot_id, ptm_key, updates):
        if not json_data or not updates or not uniprot_id or not ptm_key:
            return
        pb = _find_protbox_entry(json_data, protbox_id)
        if not pb:
            return
        overrides = pb.setdefault('ptm_overrides', {})
        prot_map = overrides.setdefault(uniprot_id, {})
        ptm_map = prot_map.setdefault(ptm_key, {})
        for key, value in updates.items():
            if value is None:
                continue
            ptm_map[key] = value

    def _parse_ptm_meta(element_id):
        if not element_id:
            return None, None
        core = str(element_id)
        if "__" in core:
            core = core.split("__", 1)[1]
        parts = core.split('_')
        if len(parts) < 3:
            return None, None
        uniprot_id = parts[0]
        ptm_key = '_'.join(parts[1:-1])
        return uniprot_id, ptm_key

    def _parse_arrow_index(value):
        if value is None:
            return None
        if isinstance(value, int):
            return value
        try:
            string_value = str(value)
        except Exception:
            return None
        if string_value.startswith("arrow_"):
            suffix = string_value.split("_", 1)[1]
            if suffix.isdigit():
                return int(suffix)
        if string_value.isdigit():
            return int(string_value)
        try:
            return int(float(string_value))
        except (TypeError, ValueError):
            return None

    def _protboxes_for_uniprot(json_data, uniprot_id):
        if not json_data or not uniprot_id:
            return []
        matches = []
        for pb in json_data.get('protbox_data', []):
            proteins = pb.get('proteins') or []
            if uniprot_id in proteins:
                matches.append(pb)
        return matches

    def _is_primary_protbox(json_data, protbox_id, uniprot_id):
        if not uniprot_id:
            return True
        matches = _protboxes_for_uniprot(json_data, uniprot_id)
        if not matches:
            return True
        first_id = str(matches[0].get('protbox_id'))
        return first_id == str(protbox_id)

    @reactive.Effect
    def load_json():
        if pathway_json.get() is not None:
            return
        loaded = load_json_data()
        cloned = _clone_json(loaded) if loaded else None
        pathway_json.set(cloned)
        if active_page.get() == "pathway":
            _set_active_json(_clone_json(cloned) if cloned is not None else None)

    @reactive.Effect
    def sync_page_selection():
        selected = input.page_selector() or "pathway"
        if selected == active_page.get():
            return
        active_page.set(selected)
        if selected == "custom":
            _ensure_custom_state()
        elif selected == "pathway":
            data = pathway_json.get()
            if data is None:
                data = load_json_data()
                pathway_json.set(_clone_json(data) if data else None)
            _set_active_json(_clone_json(data))
        else:
            json_data_reactive.set(None)

    @output
    @render.text
    def page_title():
        page = active_page.get()
        if page == "custom":
            return "Custom Pathway Builder"
        if page == "import":
            return "Import Data"
        return "Pathway Visualization"

    @output
    @render.ui
    def pathway_plot():
        json_data = json_data_reactive.get()
        if json_data is None:
            page = active_page.get()
            if page == "import":
                return ui.div("Import data coming soon.")
            return ui.div("Error: Could not load JSON data.")
        return create_pathway_svg(json_data)

    @output
    @render.text
    def debug_json():
        json_data = json_data_reactive.get()
        if json_data is None:
            return "No JSON data loaded"
        page = active_page.get()
        return f"Page: {page} | JSON keys: {list(json_data.keys())}\nProtbox count: {len(json_data.get('protbox_data', []))}"

    @reactive.Effect
    @reactive.event(input.element_moved)
    def update_positions():
        moved = input.element_moved()
        if not moved:
            return
        json_data = json_data_reactive.get()
        if not json_data:
            return
        element_type = moved.get('type')
        element_id = moved.get('id')
        x = moved.get('x')
        y = moved.get('y')
        protbox_id = moved.get('protbox_id')
        if element_type == 'prot-box':
            for pb in json_data['protbox_data']:
                if pb['protbox_id'] == element_id:
                    pb['x'] = float(x)
                    pb['y'] = float(y)
                    break
        elif element_type == 'text-box':
            blocks = json_data.get('text_data') or []
            target = None
            for tb in blocks:
                if tb is None:
                    continue
                if str(tb.get('text_id')) == str(element_id) or f"text_{tb.get('text_id')}" == str(element_id) or str(tb.get('_client_id')) == str(element_id) or str(tb.get('id')) == str(element_id):
                    target = tb
                    break
            if target is not None:
                if x is not None:
                    try:
                        target['x'] = float(x)
                    except (TypeError, ValueError):
                        pass
                if y is not None:
                    try:
                        target['y'] = float(y)
                    except (TypeError, ValueError):
                        pass
                if moved.get('width') is not None:
                    try:
                        target['width'] = float(moved.get('width'))
                    except (TypeError, ValueError):
                        pass
                if moved.get('height') is not None:
                    try:
                        target['height'] = float(moved.get('height'))
                    except (TypeError, ValueError):
                        pass
                if 'html' in moved:
                    target['html'] = moved.get('html')
                if 'label' in moved:
                    target['label'] = moved.get('label') or ''
                if 'text_style' in moved and isinstance(moved.get('text_style'), dict):
                    target['text_style'] = moved.get('text_style')
                if 'fgcolor' in moved:
                    target['fgcolor'] = moved.get('fgcolor')
        elif element_type == 'ptm-shape':
            uniprot_id, ptm_key = _parse_ptm_meta(element_id)
            is_primary = _is_primary_protbox(json_data, protbox_id, uniprot_id)
            if uniprot_id and uniprot_id in json_data['protein_data'] and is_primary:
                ptm = json_data['protein_data'][uniprot_id]['PTMs'].get(ptm_key)
                if ptm:
                    ptm['shape_x'] = float(x)
                    ptm['shape_y'] = float(y)
            _update_ptm_override(json_data, protbox_id, uniprot_id, ptm_key, {
                'shape_x': float(x) if x is not None else None,
                'shape_y': float(y) if y is not None else None,
                'ptm_position': moved.get('ptm_position')
            })
            if moved.get('placement_pinned') is True:
                _update_ptm_override(json_data, protbox_id, uniprot_id, ptm_key, {
                    'placement_pinned': True,
                    'placement_automatic': False,
                    'coordinate_space': 'viewer',
                })
        elif element_type == 'ptm-label':
            uniprot_id, ptm_key = _parse_ptm_meta(element_id)
            is_primary = _is_primary_protbox(json_data, protbox_id, uniprot_id)
            if uniprot_id and uniprot_id in json_data['protein_data'] and is_primary:
                ptm = json_data['protein_data'][uniprot_id]['PTMs'].get(ptm_key)
                if ptm:
                    ptm['label_x'] = float(x)
                    ptm['label_y'] = float(y)
                    if 'label_centering' in moved:
                        ptm['label_centering'] = moved['label_centering']
            _update_ptm_override(json_data, protbox_id, uniprot_id, ptm_key, {
                'label_x': float(x) if x is not None else None,
                'label_y': float(y) if y is not None else None,
                'label_centering': moved.get('label_centering'),
                **({'label_manual': True} if moved.get('label_manual') is True else {}),
            })
        elif element_type == 'ptm-symbol':
            uniprot_id, ptm_key = _parse_ptm_meta(element_id)
            is_primary = _is_primary_protbox(json_data, protbox_id, uniprot_id)
            if uniprot_id and uniprot_id in json_data['protein_data'] and is_primary:
                ptm = json_data['protein_data'][uniprot_id]['PTMs'].get(ptm_key)
                if ptm:
                    ptm['symbol_x'] = float(x)
                    ptm['symbol_y'] = float(y)
            _update_ptm_override(json_data, protbox_id, uniprot_id, ptm_key, {
                'symbol_x': float(x) if x is not None else None,
                'symbol_y': float(y) if y is not None else None
            })
        elif element_type == 'arrow':
            arrow_idx = _parse_arrow_index(element_id)
            arrows = json_data.get('arrows') or []
            if arrow_idx is not None and 0 <= arrow_idx < len(arrows):
                arrow = arrows[arrow_idx]
                if isinstance(arrow, dict):
                    for key in ('x1', 'y1', 'x2', 'y2'):
                        if moved.get(key) is not None:
                            try:
                                arrow[key] = float(moved.get(key))
                            except (TypeError, ValueError):
                                pass
                    if 'line' in moved and moved.get('line') is not None:
                        arrow['line'] = moved.get('line')
                    if 'dashed' in moved:
                        arrow['dashed'] = bool(moved.get('dashed'))
                    if 'color' in moved and moved.get('color') is not None:
                        arrow['color'] = moved.get('color')
                    if 'control_points' in moved:
                        control_points = moved.get('control_points')
                        if isinstance(control_points, list):
                            normalized_control_points = []
                            for point in control_points:
                                if not isinstance(point, dict):
                                    continue
                                try:
                                    normalized_control_points.append({
                                        'x': float(point.get('x', 0)),
                                        'y': float(point.get('y', 0))
                                    })
                                except (TypeError, ValueError):
                                    continue
                            arrow['control_points'] = normalized_control_points
        _set_active_json(json_data)

    @reactive.Effect
    @reactive.event(input.protein_switched)
    def update_protein_selection():
        switched = input.protein_switched()
        if not switched:
            return
        json_data = json_data_reactive.get()
        if not json_data:
            return
        protbox_id = switched.get('protbox_id')
        uniprot = switched.get('uniprot')
        for pb in json_data['protbox_data']:
            if pb['protbox_id'] == protbox_id:
                pb['selected_uniprot'] = uniprot
                break
        _set_active_json(json_data)

    @reactive.Effect
    @reactive.event(input.ptm_spawned)
    def spawn_ptm():
        spawned = input.ptm_spawned()
        if not spawned:
            return
        json_data = json_data_reactive.get()
        if not json_data:
            return
        uniprot = spawned.get('uniprot')
        ptm_key = spawned.get('ptm_key')
        protbox_id = spawned.get('protbox_id')
        is_primary = _is_primary_protbox(json_data, protbox_id, uniprot)
        if uniprot in json_data['protein_data'] and is_primary:
            ptms = json_data['protein_data'][uniprot]['PTMs']
            if ptm_key in ptms:
                ptm = ptms[ptm_key]
                ptm['shape_x'] = spawned['shape_x']
                ptm['shape_y'] = spawned['shape_y']
                ptm['ptm_position'] = spawned['ptm_position']
                ptm['label_x'] = spawned.get('label_x', ptm.get('label_x'))
                ptm['label_y'] = spawned.get('label_y', ptm.get('label_y'))
                if spawned.get('label_centering') is not None:
                    ptm['label_centering'] = spawned['label_centering']
                ptm['symbol_x'] = spawned.get('symbol_x', ptm.get('symbol_x'))
                ptm['symbol_y'] = spawned.get('symbol_y', ptm.get('symbol_y'))
        override_payload = {
            'shape_x': spawned.get('shape_x'),
            'shape_y': spawned.get('shape_y'),
            'ptm_position': spawned.get('ptm_position'),
            'label_x': spawned.get('label_x'),
            'label_y': spawned.get('label_y'),
            'label_centering': spawned.get('label_centering'),
            'symbol_x': spawned.get('symbol_x'),
            'symbol_y': spawned.get('symbol_y')
        }
        if 'hidden' in spawned:
            override_payload['hidden'] = bool(spawned.get('hidden'))
        _update_ptm_override(json_data, protbox_id, uniprot, ptm_key, override_payload)
        _set_active_json(json_data)

    @reactive.Effect
    @reactive.event(input.add_arrow)
    def add_arrow():
        added = input.add_arrow()
        if not added:
            return
        json_data = json_data_reactive.get()
        if not json_data:
            return
        new_arrow = {
            'line': added['line'],
            'x1': added['x1'],
            'y1': added['y1'],
            'x2': added['x2'],
            'y2': added['y2']
        }
        if 'dashed' in added:
            new_arrow['dashed'] = bool(added.get('dashed'))
        if added.get('color') is not None:
            new_arrow['color'] = added.get('color')
        control_points = added.get('control_points')
        if isinstance(control_points, list):
            normalized_control_points = []
            for point in control_points:
                if not isinstance(point, dict):
                    continue
                try:
                    normalized_control_points.append({
                        'x': float(point.get('x', 0)),
                        'y': float(point.get('y', 0))
                    })
                except (TypeError, ValueError):
                    continue
            if normalized_control_points:
                new_arrow['control_points'] = normalized_control_points
        json_data['arrows'].append(new_arrow)
        _set_active_json(json_data)
    @reactive.Effect
    @reactive.event(input.add_protbox)
    def add_protbox():
        added = input.add_protbox()
        if not added:
            return
        json_data = json_data_reactive.get()
        if not json_data:
            return
        protbox = added.get('protbox')
        uniprot = added.get('uniprot')
        protein_payload = added.get('protein')
        if protbox:
            if 'ptm_overrides' not in protbox or not isinstance(protbox['ptm_overrides'], dict):
                protbox['ptm_overrides'] = {}
            json_data.setdefault('protbox_data', []).append(protbox)
        if uniprot and protein_payload:
            json_data.setdefault('protein_data', {})[uniprot] = protein_payload
        _set_active_json(json_data)

    @reactive.Effect
    @reactive.event(input.add_text_box)
    def add_text_box():
        added = input.add_text_box()
        if not added:
            return
        json_data = json_data_reactive.get()
        if not json_data:
            return
        text_block = added.get('text_block') if isinstance(added, dict) else None
        if text_block:
            json_data.setdefault('text_data', []).append(text_block)
            _set_active_json(json_data)

    @reactive.Effect
    @reactive.event(input.text_box_changed)
    def update_text_box():
        payload = input.text_box_changed()
        if not payload:
            return
        json_data = json_data_reactive.get()
        if not json_data:
            return
        text_blocks = json_data.setdefault('text_data', [])
        text_id = payload.get('text_id')
        dom_id = payload.get('id')
        target = None
        for tb in text_blocks:
            if not isinstance(tb, dict):
                continue
            if text_id is not None and str(tb.get('text_id')) == str(text_id):
                target = tb
                break
            if dom_id:
                generated = f"text_{tb.get('text_id')}" if tb.get('text_id') is not None else tb.get('_client_id')
                if str(generated) == str(dom_id) or str(tb.get('_client_id')) == str(dom_id) or str(tb.get('id')) == str(dom_id):
                    target = tb
                    break
        if not target:
            return
        modified = False
        for key in ('x', 'y', 'width', 'height'):
            if payload.get(key) is not None:
                try:
                    target[key] = float(payload.get(key))
                    modified = True
                except (TypeError, ValueError):
                    pass
        for key in ('label', 'html', 'bgcolor', 'fgcolor', 'border_color'):
            if key in payload:
                target[key] = payload.get(key)
                modified = True
        if isinstance(payload.get('text_style'), dict):
            target['text_style'] = payload['text_style']
            modified = True
        if modified:
            _set_active_json(json_data)

    @reactive.Effect
    @reactive.event(input.delete_element)
    def delete_element():
        payload = input.delete_element()
        if not payload:
            return
        json_data = json_data_reactive.get()
        if not json_data:
            return
        element_type = payload.get('type')
        modified = False
        if element_type == 'prot-box':
            protbox_id = payload.get('protbox_id') or payload.get('id')
            if protbox_id is None:
                return
            protbox_id_str = str(protbox_id)
            protboxes = json_data.get('protbox_data', [])
            new_protboxes = [pb for pb in protboxes if str(pb.get('protbox_id')) != protbox_id_str]
            if len(new_protboxes) != len(protboxes):
                json_data['protbox_data'] = new_protboxes
                modified = True
            groups = json_data.get('groups')
            if isinstance(groups, list):
                updated_groups = []
                groups_changed = False
                for group in groups:
                    ids = group.get('protbox_ids') or []
                    filtered_ids = [gid for gid in ids if str(gid) != protbox_id_str]
                    if len(filtered_ids) != len(ids):
                        groups_changed = True
                    group['protbox_ids'] = filtered_ids
                    members = group.get('members')
                    if isinstance(members, list):
                        filtered_members = [m for m in members if not (isinstance(m, dict) and m.get('type') == 'prot-box' and str(m.get('id')) == protbox_id_str)]
                        if len(filtered_members) != len(members):
                            groups_changed = True
                        group['members'] = filtered_members
                    if filtered_ids or (group.get('members')):
                        updated_groups.append(group)
                    else:
                        groups_changed = True
                if len(updated_groups) != len(groups) or groups_changed:
                    json_data['groups'] = updated_groups
                    modified = True
            arrows = json_data.get('arrows', [])
            if isinstance(arrows, list):
                detached_entries = payload.get('detached_arrows') or []
                for entry in detached_entries:
                    arrow_index = entry.get('arrow_index')
                    if arrow_index is None:
                        arrow_index = _parse_arrow_index(entry.get('arrow_id'))
                    else:
                        arrow_index = _parse_arrow_index(arrow_index)
                    if arrow_index is None or arrow_index < 0 or arrow_index >= len(arrows):
                        continue
                    arrow = arrows[arrow_index]
                    if not isinstance(arrow, dict):
                        continue
                    end = entry.get('end')
                    if end not in {'start', 'end'}:
                        continue
                    x_val = entry.get('x')
                    y_val = entry.get('y')
                    if end == 'start':
                        arrow.pop('protbox_id_1', None)
                        arrow.pop('protbox_id_1_side', None)
                        if x_val is not None:
                            arrow['x1'] = float(x_val)
                        if y_val is not None:
                            arrow['y1'] = float(y_val)
                    else:
                        arrow.pop('protbox_id_2', None)
                        arrow.pop('protbox_id_2_side', None)
                        if x_val is not None:
                            arrow['x2'] = float(x_val)
                        if y_val is not None:
                            arrow['y2'] = float(y_val)
                    modified = True
                for arrow in arrows:
                    if not isinstance(arrow, dict):
                        continue
                    if str(arrow.get('protbox_id_1')) == protbox_id_str:
                        arrow.pop('protbox_id_1', None)
                        arrow.pop('protbox_id_1_side', None)
                        modified = True
                    if str(arrow.get('protbox_id_2')) == protbox_id_str:
                        arrow.pop('protbox_id_2', None)
                        arrow.pop('protbox_id_2_side', None)
                        modified = True
        elif element_type == 'arrow':
            arrow_idx = payload.get('arrow_index')
            if arrow_idx is None:
                arrow_idx = _parse_arrow_index(payload.get('id'))
            arrow_index = _parse_arrow_index(arrow_idx)
            if arrow_index is not None:
                arrows = json_data.get('arrows', [])
                if 0 <= arrow_index < len(arrows):
                    arrows.pop(arrow_index)
                    modified = True
        elif element_type == 'compound':
            compounds = json_data.get('compound_data')
            if isinstance(compounds, list):
                comp_id = payload.get('compound_id')
                dom_id = payload.get('id')
                def _match(comp, idx):
                    if comp_id is not None and str(comp.get('compound_id')) == str(comp_id):
                        return True
                    if dom_id:
                        generated = f"compound_{comp.get('compound_id') or idx}"
                        return generated == dom_id
                    return False
                new_compounds = [comp for idx, comp in enumerate(compounds) if not _match(comp, idx)]
                if len(new_compounds) != len(compounds):
                    json_data['compound_data'] = new_compounds
                    modified = True
        elif element_type == 'text-box':
            text_blocks = json_data.get('text_data')
            if isinstance(text_blocks, list):
                text_id = payload.get('text_id')
                dom_id = payload.get('id')
                def _match(tb, idx):
                    if text_id is not None and str(tb.get('text_id')) == str(text_id):
                        return True
                    if dom_id:
                        generated = f"text_{tb.get('text_id') or idx}"
                        return generated == dom_id
                    return False
                new_blocks = [tb for idx, tb in enumerate(text_blocks) if not _match(tb, idx)]
                if len(new_blocks) != len(text_blocks):
                    json_data['text_data'] = new_blocks
                    modified = True
        elif element_type == 'ptm':
            protbox_id = payload.get('protbox_id')
            uniprot = payload.get('uniprot')
            ptm_key = payload.get('ptm_key')
            if protbox_id and uniprot and ptm_key:
                pb = _find_protbox_entry(json_data, protbox_id)
                if pb:
                    overrides = pb.setdefault('ptm_overrides', {})
                    uni_map = overrides.setdefault(str(uniprot), {})
                    ptm_map = uni_map.setdefault(ptm_key, {})
                    ptm_map['hidden'] = True
                    modified = True
        if modified:
            _set_active_json(json_data)

    @reactive.Effect
    @reactive.event(input.groups_changed)
    def sync_groups():
        payload = input.groups_changed()
        if not payload:
            return
        groups_payload = payload.get('groups')
        if not isinstance(groups_payload, list):
            return
        json_data = json_data_reactive.get()
        if not json_data:
            return
        cleaned = []
        for group in groups_payload:
            if not isinstance(group, dict):
                continue
            clean_entry = {}
            if group.get('group_id') is not None:
                clean_entry['group_id'] = str(group.get('group_id'))
            if 'show_box' in group:
                clean_entry['show_box'] = bool(group.get('show_box'))
            if group.get('box_padding') is not None:
                try:
                    clean_entry['box_padding'] = float(group.get('box_padding'))
                except (TypeError, ValueError):
                    pass
            if group.get('box_radius') is not None:
                try:
                    clean_entry['box_radius'] = float(group.get('box_radius'))
                except (TypeError, ValueError):
                    pass
            if group.get('anchor_member') is not None:
                clean_entry['anchor_member'] = str(group.get('anchor_member'))
            members_payload = group.get('members')
            if isinstance(members_payload, list):
                clean_members = []
                for member in members_payload:
                    if not isinstance(member, dict):
                        continue
                    mtype = member.get('type')
                    mid = member.get('id') or member.get('group_id') or member.get('protbox_id')
                    if mtype in ('group', 'prot-box', 'compound', 'text-box', 'figure-key', 'arrow') and mid is not None:
                        clean_members.append({'type': mtype, 'id': mid})
                clean_entry['members'] = clean_members
            prot_ids = group.get('protbox_ids')
            if isinstance(prot_ids, list):
                clean_entry['protbox_ids'] = [str(pid) for pid in prot_ids]
            cleaned.append(clean_entry)
        json_data['groups'] = cleaned
        _set_active_json(json_data)

    @reactive.Effect
    @reactive.event(input.save_json)
    def save_json():
        json_data = json_data_reactive.get()
        if json_data:
            save_json_data(json_data)



app = App(app_ui, server)

if __name__ == "__main__":
    app.run()
