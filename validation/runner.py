"""GUI-free production adapters and evidence capture. No selection algorithm lives here."""
from __future__ import annotations

import base64
import contextlib
import copy
import csv
import hashlib
import importlib.metadata
import io
import json
import math
import os
from pathlib import Path
import platform
import subprocess
import traceback
import warnings
from unittest.mock import patch

from validation.dependency_paths import PDFJS_DIR, SVGJS_FILE

ROOT = Path(__file__).resolve().parents[1]


class Blocked(Exception):
    pass


def write_json(path, value):
    def encode(item):
        if isinstance(item, float) and not math.isfinite(item):
            return {"status": "nonfinite", "raw_value": str(item)}
        if isinstance(item, dict):
            return {k: encode(v) for k, v in item.items()}
        if isinstance(item, (list, tuple)):
            return [encode(v) for v in item]
        return item
    Path(path).write_text(json.dumps(encode(value), indent=2, ensure_ascii=True, allow_nan=False) + "\n", encoding="utf-8")


def checksum(path):
    path = Path(path)
    if not path.is_file():
        return {"path": str(path), "available": False}
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            h.update(block)
    return {"path": str(path), "available": True, "bytes": path.stat().st_size, "sha256": h.hexdigest()}


def git(*args):
    return subprocess.check_output(["git", "-C", str(ROOT), *args], text=True, encoding="utf-8").strip()


def manifest(config, resources):
    from MapKinase_WebApp.version import __version__
    return {
        "application_version": __version__,
        "source_commit": git("rev-parse", "HEAD"),
        "working_tree_status": git("status", "--short", "--untracked-files=normal"),
        "tracked_diff_sha256": hashlib.sha256(subprocess.check_output(["git", "-C", str(ROOT), "diff", "HEAD", "--binary"])).hexdigest(),
        "configuration": config,
        "python": platform.python_version(), "platform": platform.platform(),
        "dependencies": {d.metadata["Name"]: d.version for d in importlib.metadata.distributions() if d.metadata["Name"]},
        "resources": [checksum(p) for p in sorted(set(map(str, resources)))],
        "production_changes_by_runner": False,
    }


def resolve(config, value):
    path = Path(value).expanduser()
    return path.resolve() if path.is_absolute() else (Path(config["_config_dir"]) / path).resolve()


def unavailable(reason):
    return {"status": "unavailable", "reason": reason}


def read_dataset(path, role, required, comparisons):
    """Use production validators; CSV reading only adapts validated table to GUI schema."""
    from MapKinase_WebApp import m1_file_processor as m1
    if not path.is_file():
        raise Blocked(f"Missing {role} input: {path}")
    if role == "protein":
        validation = m1.validate_protein_file(str(path))
    elif role == "ptm":
        validation = m1.validate_ptm_file(str(path), required)
    else:
        raise Blocked("Metabolite upload validation is nested in m5; this adapter does not bypass it")
    if not validation.valid:
        raise ValueError(f"Production {role} validation rejected {path}: {validation.errors}")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.reader(handle, delimiter=m1._detect_delimiter(str(path))))
    headers = [m1._clean_header(h, i) for i, h in enumerate(rows[0])]
    # Retain file order. Reordering here would conceal the bug under investigation.
    main = [h for h in validation.comparisons if not comparisons or h in comparisons]
    if comparisons and set(main) != set(comparisons):
        raise ValueError(f"Requested comparisons missing from {role}: {set(comparisons) - set(main)}")
    return {"headers": headers, "rows": rows[1:], "main_columns": main,
            "tooltip_columns": [h for h in headers if h.startswith("T:")],
            "input_path": str(path)}


def read_metabolite_search_fixture(path):
    """Load the deterministic CST catalog fixture; this does not claim upload validation."""
    from MapKinase_WebApp import m1_file_processor as m1
    if not path.is_file():
        raise Blocked(f"Missing metabolite fixture: {path}")
    with path.open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.reader(handle, delimiter=m1._detect_delimiter(str(path))))
    if not rows:
        raise ValueError(f"Metabolite fixture has no rows: {path}")
    headers = [m1._clean_header(value, index) for index, value in enumerate(rows[0])]
    return {"headers": headers, "rows": rows[1:],
            "main_columns": [header for header in headers if header.startswith("C:")],
            "tooltip_columns": [header for header in headers if header.startswith("T:")],
            "hmdb_column": headers[0] if headers else "", "input_path": str(path)}


def source_rows(dataset):
    if not dataset:
        return []
    return [{"input_path": dataset["input_path"], "row_number": i + 2,
             "values": dict(zip(dataset["headers"], row))} for i, row in enumerate(dataset["rows"])]


@contextlib.contextmanager
def observe_cst(module, protein):
    """Record actual return identities, forwarding original arguments and return object."""
    events, context = [], {}
    choose, build = module._choose_cst_display_row, module._build_editable_node_from_saved_entry
    select = module.representative_row

    def record(row, value, header, position, observation):
        events.append({"node_id": context.get("node_id"), "comparison_header": str(header),
                       "segment_position": position, "returned_row": copy.deepcopy(row), "returned_value": value,
                       "source_rows_matching_return": [r for r in source_rows(protein)
                           if row is not None and all(row.get(k) == v for k, v in r["values"].items())],
                       "selection_reason": unavailable("Production selector returns row/value, not reason"),
                       "observation": observation})

    def choose_observed(matches, headers, header, ptm_index, fc_idx, **kwargs):
        context["in_choose"] = True
        try:
            result = choose(matches, headers, header, ptm_index, fc_idx, **kwargs)
        finally:
            context.pop("in_choose", None)
        row, value = result
        record(row, value, header, fc_idx, "_choose_cst_display_row return; not inferred from mapping or color")
        return result

    def select_observed(rows, columns, accession_column, ptm_index=None):
        row = select(rows, columns, accession_column, ptm_index)
        # Saved-entry nodes choose one row for every comparison; _choose_cst_display_row
        # calls this too, and records its own return.
        if not context.get("in_choose"):
            for position, header in enumerate(columns, 1):
                record(row, module.finite_value(row.get(header)) if row is not None else None, header, position,
                       "representative_row return for the node; not inferred from mapping or color")
        return row

    def build_observed(*args, **kwargs):
        previous = dict(context)
        context["node_id"] = args[1].get("id")
        try:
            return build(*args, **kwargs)
        finally:
            context.clear()
            context.update(previous)

    with patch.object(module, "_choose_cst_display_row", choose_observed), \
            patch.object(module, "representative_row", select_observed), \
            patch.object(module, "_build_editable_node_from_saved_entry", build_observed):
        yield events


def build_cst(config, resources):
    from MapKinase_WebApp import m7_cst_viewer as cst
    from MapKinase_WebApp.d2_psp_regulatorysites import annotate_ptm_dataset
    from MapKinase_WebApp.mk_selection_rules import parse_site_positions
    requested = config.get("comparisons", [])
    inputs = config["inputs"]
    protein = read_dataset(resolve(config, inputs["protein"]), "protein", [], requested)
    ptm = read_dataset(resolve(config, inputs["ptm"]), "ptm", protein["main_columns"], requested) if inputs.get("ptm") else None
    resources.extend(resolve(config, p) for p in inputs.values() if p)
    metabolite = read_metabolite_search_fixture(resolve(config, inputs["metabolite"])) if inputs.get("metabolite") else None
    annotations = config.get("regulatory_annotations")
    if annotations and ptm:
        path = resolve(config, annotations)
        resources.append(path)
        rows = json.loads(path.read_text(encoding="utf-8"))
        table = {(r["accession"], str(r["position"]), r["species"], "phosphorylation"): r["fields"] for r in rows}
        annotated = annotate_ptm_dataset(ptm, config["species"], table)
        ptm.update(annotated)
    elif config.get("use_psp_resources") and ptm:
        from MapKinase_WebApp.d2_psp_regulatorysites import load_regulatory_sites
        resources.append(ROOT / "MapKinase_WebApp/annotation_files/phosphositeplus_files/Regulatory_sites.gz")
        psp_map = load_regulatory_sites(str(ROOT / "MapKinase_WebApp"))
        annotated = annotate_ptm_dataset(ptm, config["species"], psp_map)
        ptm.update(annotated)
        ptm["psp_provenance"] = []
        for row_number, row in enumerate(ptm.get("rows", []), 2):
            accession = str(row[0]).strip() if row else ""
            positions = parse_site_positions(row[1] if len(row) > 1 else "")
            position_records = {
                str(position): psp_map.get((accession, str(position), str(config["species"]).lower(), "phosphorylation"))
                for position in positions
            } if accession else {}
            position = str(positions[0]) if len(positions) == 1 else ";".join(str(value) for value in positions)
            ptm["psp_provenance"].append({
                "input_row_number": row_number,
                "accession": accession,
                "position": position,
                "positions": positions,
                "species": str(config["species"]).lower(),
                "matched": any(position_records.values()),
                "records_by_position": position_records or unavailable("No matching integrated PSP Regulatory_sites record"),
            })
    pathway = config["pathway"]
    base = resolve(config, pathway.get("base_dir", str(ROOT / "stored_pathways/cst")))
    if not base.is_dir():
        raise Blocked(f"Missing CST directory: {base}")
    if base.name.lower() != "cst":
        raise ValueError("Production CST resolver only honors a base directory named 'cst'; refusing silent fallback to repository resources")
    catalog = cst.get_cst_pathway_catalog(base)
    entry = next((e for e in catalog if e["id"] == pathway["identifier"]), None)
    if not entry:
        raise Blocked(f"CST pathway not found: {pathway['identifier']} in {base}")
    resources.extend([entry["file_path"], Path(entry["file_path"]).with_suffix(".mapkinase.json")])
    settings = dict(config.get("display", {}))
    allowed = {"negative_color", "positive_color", "max_negative", "max_positive", "gradient_stops", "prot_outline_width", "use_black_protein_outlines", "simple_kegg_mode", "temporal_mode"}
    unknown = set(settings) - allowed - {"ptm", "active_comparison"}
    if unknown:
        raise ValueError(f"Unsupported display settings: {sorted(unknown)}")
    cst._GRADIENT_STOPS_CTX.set(None)
    with observe_cst(cst, protein) as events:
        payload = cst.load_cst_pathway_payload(pathway["identifier"], base_dir=base, protein_dataset=protein,
            ptm_dataset=ptm, metabolite_dataset=metabolite,
            ptm_settings=settings.get("ptm", {}), **{k: v for k, v in settings.items() if k in allowed})
    if payload is None:
        raise RuntimeError("CST loader returned None")
    if settings.get("active_comparison"):
        payload["_active_fc_index"] = protein["main_columns"].index(settings["active_comparison"]) + 1
    rendered = cst.create_cst_pathway_viewer(payload, export_key="validation")
    return payload, str(rendered), {"protein": protein, "ptm": ptm, "metabolite": metabolite}, events


def browser_capture(markup, config, out, resources, interaction=None):
    """Execute untouched production viewer JS; observe DOM/state and call native export hooks."""
    try:
        from playwright.sync_api import TimeoutError as PlaywrightTimeoutError, sync_playwright
    except ImportError as exc:
        raise Blocked("Install validation/requirements.txt for headless capture") from exc
    options = config.get("browser", {})
    vendor = resolve(config, options.get("pdfjs_dir", str(PDFJS_DIR)))
    from validation.prepare_browser_assets import ASSETS
    for name in ["pdf.min.js", "pdf.worker.min.js"]:
        if not (vendor / name).is_file():
            raise Blocked(f"Missing PDF.js 3.11.174 asset: {vendor / name}; see validation/README.md")
        resources.append(vendor / name)
        if checksum(vendor / name)["sha256"] != ASSETS[name]:
            raise Blocked(f"Unsupported/corrupt PDF.js asset: {vendor / name}; expected pinned 3.11.174 checksum")
    logs, errors, blocked_requests = [], [], []
    # The production markup already includes PDF.js. Fulfill its original CDN URL
    # locally rather than loading a second copy or changing the viewer script.
    html = '<!doctype html><html><head><meta charset="utf-8"></head><body>' + markup + '</body></html>'
    (out / "viewer.html").write_text(html, encoding="utf-8")
    with sync_playwright() as playwright:
        launch = {"headless": True}
        if options.get("executable"):
            executable = resolve(config, options["executable"])
            if not executable.is_file():
                raise Blocked(f"Browser executable missing: {executable}")
            launch["executable_path"] = str(executable)
        else:
            launch["channel"] = options.get("channel", "chrome")
        try:
            browser = playwright.chromium.launch(**launch)
        except Exception as exc:
            raise Blocked(f"Headless browser unavailable: {exc}") from exc
        try:
            page = browser.new_page(viewport={"width": 1200, "height": 900}, device_scale_factor=1)
            page.on("console", lambda message: logs.append({"type": message.type, "text": message.text}))
            page.on("pageerror", lambda error: errors.append(str(error)))

            def route(request):
                url = request.request.url
                if url == "http://validation.invalid/viewer.html":
                    request.fulfill(body=html, content_type="text/html")
                elif url.endswith("/pdf.worker.min.js"):
                    request.fulfill(path=str(vendor / "pdf.worker.min.js"), content_type="application/javascript", headers={"Access-Control-Allow-Origin": "*"})
                elif url in {"http://validation.invalid/pdf.min.js", "https://cdnjs.cloudflare.com/ajax/libs/pdf.js/3.11.174/pdf.min.js"}:
                    request.fulfill(path=str(vendor / "pdf.min.js"), content_type="application/javascript")
                elif url == "https://cdnjs.cloudflare.com/ajax/libs/svg.js/3.2.0/svg.min.js":
                    request.fulfill(path=str(SVGJS_FILE), content_type="application/javascript")
                elif url.startswith(("chrome://", "chrome-extension://", "data:", "blob:")):
                    request.continue_()
                else:
                    blocked_requests.append(url)
                    request.abort()

            page.route("**/*", route)
            page.goto("http://validation.invalid/viewer.html")
            try:
                page.wait_for_function("() => Object.values(window.__mapkinaseCstRenderState || {}).some(s => s.hasSuccessfulRender) && document.querySelector('svg [data-node-id]')", timeout=15000)
                page.evaluate("() => document.fonts.ready")
                # Wait two frames so SVG attributes and auto placements belong to completed render.
                page.evaluate("() => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))")
            except Exception:
                (out / "browser_failed.html").write_text(page.content(), encoding="utf-8")
                page.screenshot(path=str(out / "browser_failed.png"), full_page=True)
                raise RuntimeError("Production viewer did not complete render; see browser diagnostics")
            metabolite_hmdb = str(options.get("add_metabolite_hmdb") or "").strip()
            manual_metabolite_action = None
            if metabolite_hmdb:
                manual_metabolite_action = page.evaluate("""hmdbId => {
                    const api=Object.values(window.__mkCstViewerControls || {}).find(item => item && typeof item.addCompound === 'function');
                    if (!api) return {added:false, reason:'CST compound controls unavailable'};
                    const added=api.addCompound(hmdbId);
                    const state=Object.values(window.__mapkinaseCstRenderState || {}).find(item => item && Array.isArray(item.editableNodes));
                    const node=state && state.editableNodes.find(item => item && item.compoundHmdbId === hmdbId);
                    return {added:!!added, node_id:node && node.id, node:node || null};
                }""", metabolite_hmdb)
                if not manual_metabolite_action or not manual_metabolite_action.get("added"):
                    raise RuntimeError(f"Production CST viewer could not add metabolite {metabolite_hmdb}: {manual_metabolite_action}")
                action_node_id = str(manual_metabolite_action.get("node_id") or "")
                body = page.locator(f'[data-role="body"][data-node-id={json.dumps(action_node_id)}]').first
                bounds = body.bounding_box()
                if not bounds:
                    raise RuntimeError(f"Added metabolite body is not present in the production SVG: {action_node_id}")
                drag_by = options.get("metabolite_drag_by_pixels", [90, 60])
                start_x = bounds["x"] + (bounds["width"] * 0.5)
                start_y = bounds["y"] + (bounds["height"] * 0.5)
                page.mouse.move(start_x, start_y)
                page.mouse.down()
                page.mouse.move(start_x + float(drag_by[0]), start_y + float(drag_by[1]), steps=6)
                page.mouse.up()
                page.evaluate("() => new Promise(r => requestAnimationFrame(() => requestAnimationFrame(r)))")
                manual_metabolite_action = page.evaluate("""({hmdbId,nodeId,start}) => {
                    const state=Object.values(window.__mapkinaseCstRenderState || {}).find(item => item && Array.isArray(item.editableNodes));
                    const node=state && state.editableNodes.find(item => item && item.compoundHmdbId === hmdbId && item.id === nodeId);
                    return {added:!!node, node_id:nodeId, start_position:start, node:node || null};
                }""", {"hmdbId": metabolite_hmdb, "nodeId": action_node_id,
                     "start": {"cx": manual_metabolite_action["node"].get("cx"), "cy": manual_metabolite_action["node"].get("cy")}})
            state = page.evaluate("""() => {
                const state = Object.values(window.__mapkinaseCstRenderState || {})[0];
                const svg = document.querySelector('svg[id^="cst-overlay-"]');
                return {editable_nodes: state.editableNodes, auto_ptm_placements: state.autoPtmPlacements,
                    has_successful_render: state.hasSuccessfulRender,
                    svg: svg.outerHTML,
                    glyphs: Array.from(svg.querySelectorAll('path,ellipse,circle,rect,text,line,image,polygon,polyline')).map((e,i) => ({
                        dom_index:i, tag:e.tagName, text:e.tagName==='text'?e.textContent:null,
                        attributes:Object.fromEntries(Array.from(e.attributes).map(a=>[a.name,a.value])),
                        parent_attributes:Object.fromEntries(Array.from(e.parentElement.attributes).map(a=>[a.name,a.value])),
                        screen_bbox:(()=>{let b=e.getBoundingClientRect();return {x:b.x,y:b.y,width:b.width,height:b.height}})(),bbox:(()=>{try{let b=e.getBBox();return {x:b.x,y:b.y,width:b.width,height:b.height}}catch{return null}})()
                    })),
                    visible_text: Array.from(svg.querySelectorAll('text')).map(e=>e.textContent),
                    temporal_segments: Array.from(svg.querySelectorAll('[data-role="node-temporal-segment"]')).map(e=>({node_id:e.getAttribute('data-node-id'),comparison_index:Number(e.getAttribute('data-comparison-index')),comparison_name:e.getAttribute('data-comparison-name'),fold_change:e.getAttribute('data-fold-change'),fill:e.getAttribute('fill')})),
                    visible_ptm_glyph_ids: Array.from(new Set(Array.from(svg.querySelectorAll('[data-role="ptm-body"]')).map(e=>e.getAttribute('data-ptm-id'))))};
            }""")
            if manual_metabolite_action:
                state["manual_metabolite_action"] = manual_metabolite_action
            (out / "rendered.svg").write_text(state.pop("svg"), encoding="utf-8")
            (out / "rendered.html").write_text(page.content(), encoding="utf-8")
            page.screenshot(path=str(out / "rendered.png"), full_page=True)
            if options.get("capture_site_annotation_tooltips"):
                target_placement = next((item for item in state.get("auto_ptm_placements", []) if item.get("siteLabel") == "125;127"), None)
                if target_placement is None:
                    state["site_annotation_tooltip"] = {"error": "No explicit 125;127 PTM placement was rendered"}
                else:
                    ptm_id = str(target_placement.get("id") or "")
                    body = page.locator(f'[data-role="ptm-body"][data-ptm-id={json.dumps(ptm_id)}]')
                    if body.count():
                        # The annotation symbol can be the topmost layer at the body's center.
                        body.first.scroll_into_view_if_needed()
                        box = body.first.bounding_box()
                        x, y = box["x"] + box["width"] / 2, box["y"] + box["height"] / 2
                        page.mouse.move(x, y)
                        try:
                            page.locator('.cst-viewer-tooltip:visible').wait_for(timeout=5000)
                        except PlaywrightTimeoutError:
                            pass  # Capture the missing tooltip and screenshot as assertion evidence below.
                        state["site_annotation_tooltip"] = page.evaluate("""() => {
                            const tip = Array.from(document.querySelectorAll('.cst-viewer-tooltip, .mk-viewer-tooltip')).find(el => getComputedStyle(el).display !== 'none' && el.innerHTML.trim());
                            if (!tip) return {error: 'Hover tooltip did not appear'};
                            const rect = el => { const r=el.getBoundingClientRect(); return {x:r.x,y:r.y,width:r.width,height:r.height}; };
                            return {text:tip.innerText, html:tip.innerHTML, bbox:rect(tip), cards:Array.from(tip.querySelectorAll('.ptm-site-annotation-card')).map(el=>({text:el.innerText,bbox:rect(el)}))};
                        }""")
                        page.screenshot(path=str(out / "site_annotation_tooltip.png"), full_page=True)
                        state["site_annotation_tooltip_screenshot"] = "site_annotation_tooltip.png"
                        page.mouse.move(2, 2)
                    else:
                        state["site_annotation_tooltip"] = {"error": f"PTM DOM target not found: {ptm_id}"}
            export = page.evaluate("() => window.__mkExportSnapshotMap.validation()")
            if not isinstance(export, dict):
                raise RuntimeError("Production native JSON export returned no object")
            state["export"] = export
            write_json(out / "application_export.json", export)
            native_svg = page.evaluate("async () => await window.__mkExportSvgMap.validation()")
            if not isinstance(native_svg, dict) or not native_svg.get("text"):
                raise RuntimeError("Production native SVG export returned no SVG text")
            write_json(out / "application_svg_export.json", native_svg)
            if native_svg and native_svg.get("text"):
                (out / "application_export.svg").write_text(native_svg["text"], encoding="utf-8")
            # Observe the real node context menu, without adding synthetic hidden records.
            menus = []
            for node in state["editable_nodes"] or []:
                selector = f'[data-role="body"][data-node-id={json.dumps(node["id"])}]'
                target = page.locator(selector).first
                target.dispatch_event("contextmenu", {"button": 2, "clientX": 300, "clientY": 250})
                menu = page.locator('.cst-node-context-menu')
                menus.append({"node_id": node["id"], "text": menu.all_text_contents(),
                    "ptm_site_labels": menu.locator('[data-observation-id] > span:last-child').all_text_contents()})
                page.mouse.click(2, 2)
            state["context_menus"] = menus
            if options.get("validation_action"):
                action = options["validation_action"]
                page.locator('[data-role="body"][data-node-id="node-family"]').first.dispatch_event("contextmenu", {"button":2,"clientX":300,"clientY":250})
                item = "Protein" if action == "select-beta" else "PTMs"
                label = "Beta" if action == "select-beta" else "10"
                clicked = page.evaluate("""({item,label}) => {
                    const menu=document.querySelector('.cst-node-context-menu');
                    const parent=Array.from(menu.children).find(e=>e.firstChild?.textContent===item);
                    const sub=parent?.querySelector('div');
                    const entry=Array.from(sub?.children||[]).find(e=>e.lastElementChild?.textContent===label);
                    if(!entry)return false; entry.click(); return true;
                }""",{"item":item,"label":label})
                if not clicked:
                    raise RuntimeError(f"Requested real context-menu item unavailable: {item}/{label}")
                if action == "recover-site10":
                    # Reselect the same member through the real UI, causing a
                    # placement rebuild. Explicitly recovered sites must persist.
                    page.locator('[data-role="body"][data-node-id="node-family"]').first.dispatch_event("contextmenu", {"button":2,"clientX":300,"clientY":250})
                    page.evaluate("""() => {
                        const menu=document.querySelector('.cst-node-context-menu');
                        const parent=Array.from(menu.children).find(e=>e.firstChild?.textContent==='Protein');
                        const entry=Array.from(parent.querySelector('div').children).find(e=>e.querySelector('span:last-child')?.textContent==='Alpha');
                        if(!entry)throw new Error('Alpha option unavailable');entry.click();
                    }""")
                state["validation_action"] = page.evaluate("""() => {
                    const s=Object.values(window.__mapkinaseCstRenderState)[0];
                    const svg=document.querySelector('svg[id^="cst-overlay-"]');
                    return {nodes:s.editableNodes,placements:s.autoPtmPlacements,export:window.__mkExportSnapshotMap.validation(),
                        glyphs:Array.from(svg.querySelectorAll('path,ellipse,circle,rect,text,line,image')).map((e,i)=>({dom_index:i,tag:e.tagName,text:e.tagName==='text'?e.textContent:null,attributes:Object.fromEntries(Array.from(e.attributes).map(a=>[a.name,a.value])),parent_attributes:Object.fromEntries(Array.from(e.parentElement.attributes).map(a=>[a.name,a.value])),screen_bbox:(()=>{let b=e.getBoundingClientRect();return {x:b.x,y:b.y,width:b.width,height:b.height}})(),bbox:(()=>{let b=e.getBBox();return {x:b.x,y:b.y,width:b.width,height:b.height}})()})),
                        visible_ptm_glyph_ids:Array.from(new Set(Array.from(svg.querySelectorAll('[data-role="ptm-body"]')).map(e=>e.getAttribute('data-ptm-id'))))};
                }""")
                action_svg=page.evaluate("async () => await window.__mkExportSvgMap.validation()")
                (out/'after_action.svg').write_text(action_svg['text'],encoding='utf-8')
                state['validation_action']['report_svg']='after_action.svg'
                page.screenshot(path=str(out/"after_action.png"),full_page=True)
                write_json(out/"after_action.json",state["validation_action"])
            state["comparison_name_legend"] = page.locator('[data-comparison-legend] [data-comparison-name]').all_text_contents()
            state["browser_version"] = browser.version
            state["export_formats"] = {"native_json": "application_export.json", "native_svg": "application_export.svg", "observed_svg": "rendered.svg", "screenshot": "rendered.png", "source_pdf_background": "pathway.pdf"}
            if interaction is not None:
                state["interaction"] = interaction(page, state)
            write_json(out / "browser.json", state)
            if errors or any(log["type"] == "error" for log in logs):
                raise RuntimeError("Production viewer emitted browser errors; see browser_diagnostics.json")
            return state
        finally:
            write_json(out / "browser_diagnostics.json", {"console": logs, "page_errors": errors, "blocked_requests": blocked_requests})
            browser.close()


def evidence(payload, datasets, observations, rendered):
    protein, ptm = datasets["protein"], datasets.get("ptm")
    nodes = payload.get("initial_editable_nodes") or payload.get("overlay_nodes") or []
    indexed = payload["auto_ptm_payload"].get("items_by_uniprot", {})
    excluded = [r for r in source_rows(ptm) if not any(str(row.get("site_label")) == str(list(r["values"].values())[1])
                for row in indexed.get(str(list(r["values"].values())[0]), []))]
    return {
        "schema_version": 1, "backend": "cst", "source_rows": {k: source_rows(v) for k, v in datasets.items()},
        "protein_segment_headers_in_file_order": protein["main_columns"],
        "ptm_segment_headers_in_file_order": ptm["main_columns"] if ptm else [],
        "comparison_association_basis": "Protein-file C: order, as documented by m5_main_ui.py:6365; no names invented for renderer",
        "nodes": nodes, "selection_return_observations": observations,
        "site_inventory": {"input": source_rows(ptm), "production_index": payload["auto_ptm_payload"],
                           "psp_provenance": ptm.get("psp_provenance", unavailable("PSP resource was not enabled for this run")) if ptm else unavailable("No PTM dataset was configured for this run"),
                           "rendered_placements": rendered.get("auto_ptm_placements") if rendered else unavailable("No completed browser render"),
                           "omitted_sites": unavailable("Compare input/index/placements; production does not emit omitted-site provenance"),
                           "input_rows_absent_from_index_exact_id_position_comparison": excluded,
                           "difference_method": "Observational exact input accession/site vs index key/site_label comparison, not a claim about intended selection",
                           "selection_reasons": unavailable("No reason field in production payload"),
                           "residue_letter": unavailable("Input/production identity has numeric position only"),
                           "modification_type": unavailable("Not present in CST site identity"),
                           "annotation_source": unavailable("See manifest configuration: configured map/PSP resource if supplied; no per-site source provenance emitted by application")},
        "browser_capture": "browser.json" if rendered else unavailable("See run result"),
        "note": "Observer returns are separate from static label/matchedUniprot; disagreements are deliberately preserved.",
    }


def run(config, output=None):
    config = copy.deepcopy(config)
    out = Path(output) if output else resolve(config, config["output_directory"])
    out.mkdir(parents=True, exist_ok=True)
    if (out / "run.json").exists():
        raise ValueError(f"Refusing to overwrite completed run: {out}")
    resources = list((ROOT / "validation").glob("*.py")) + list((ROOT / "MapKinase_WebApp").glob("*.py"))
    resources += [ROOT / "requirements.txt"]
    resources += [ROOT/'exceptions_file.txt', ROOT/'MapKinase_WebApp/exceptions_file.txt']
    resources += list((ROOT / "MapKinase_WebApp/icons").glob("*.svg"))
    resources += list((ROOT / "MapKinase_WebApp/annotation_files").glob("*.tsv"))
    # Freeze any potentially consulted mapping/index resources as well as explicit inputs.
    resources += list((ROOT / "MapKinase_WebApp/annotation_files").glob("*.txt"))
    resources += list((ROOT / "MapKinase_WebApp/cache").glob("*review*.tsv"))
    resources += [ROOT / "MapKinase_WebApp/cache/CST_pathway_module_index.json",
                  ROOT / "MapKinase_WebApp/cache/complex_or_process_only_annotated_nested_components.tsv",
                  ROOT / "stored_pathways/hmdb_metabolites_parsed.csv"]
    resources += [resolve(config,p) for p in config.get("inputs",{}).values() if p]
    if config.get("regulatory_annotations"):
        resources.append(resolve(config,config["regulatory_annotations"]))
    result = {"status": "ERROR", "error_category": None, "warnings": [], "errors": [], "output_directory": str(out.resolve())}
    stream = io.StringIO()
    payload = datasets = observed = rendered = None
    caught = []
    phase = "preflight"
    network_attempts = []
    # Block accidental HTTP requests in production mapping/download functions.
    def no_network(*args, **kwargs):
        network_attempts.append("Production requests.Session.request was invoked; request blocked")
        raise Blocked("Unexpected production network request; supply local cached/mapping resources")
    try:
        with contextlib.redirect_stdout(stream), contextlib.redirect_stderr(stream), warnings.catch_warnings(record=True) as caught, patch("requests.sessions.Session.request", no_network):
            backend = config["pathway"]["backend"]
            if backend not in {"cst","kegg","wikipathways"}:
                raise Blocked(f"Backend adapter '{backend}' not implemented; no substitute renderer used")
            if config.get("species") not in {"human", "mouse", "rat", "fly", "yeast"}:
                raise ValueError("species must be human, mouse, rat, fly or yeast")
            if config["species"] != "human" and not config.get("identifiers_already_mapped", False):
                raise Blocked("Non-human ortholog enrichment lives in m5 GUI; supply explicitly pre-mapped dataset or use human synthetic IDs")
            phase = "production_validation_mapping_payload"
            if backend=='cst':
                payload, markup, datasets, observed = build_cst(config, resources)
            else:
                from validation.web_backend import build_web
                payload, markup, datasets, observed, parsed = build_web(config, resources)
                write_json(out/'parsed_pathway.json',parsed)
                source=resolve(config,config['pathway']['file'])
                (out/('pathway_source'+source.suffix)).write_bytes(source.read_bytes())
            write_json(out / "payload.json", payload)
            write_json(out / "selection_observations.json", observed)
            (out / "production_viewer.html").write_text(markup, encoding="utf-8")
            if payload.get("pdf_base64"):
                (out / "pathway.pdf").write_bytes(base64.b64decode(payload["pdf_base64"]))
            if network_attempts:
                raise Blocked("Production attempted network lookup; local resources insufficient (even if the loader swallowed the exception)")
            if config.get("browser", {}).get("enabled", True):
                phase = "production_browser_render_and_export"
                if backend=='cst':
                    rendered = browser_capture(markup, config, out, resources)
                else:
                    from validation.web_backend import capture_web
                    rendered = capture_web(markup, config, out, resources)
            else:
                result["warnings"].append("Browser disabled: payload/HTML only, actual rendering unavailable")
            result["status"] = "COMPLETE" if rendered else "INCOMPLETE"
    except Blocked as exc:
        result.update(status="BLOCKED", error_category="resource_or_capability")
        result["errors"].append(str(exc))
    except (ModuleNotFoundError, FileNotFoundError) as exc:
        result.update(status="BLOCKED", error_category="missing_dependency_or_resource")
        result["errors"].append(str(exc))
    except Exception as exc:
        result.update(status="ERROR", error_category="execution")
        result["errors"].append({"type": type(exc).__name__, "message": str(exc), "traceback": traceback.format_exc()})
    finally:
        result["last_phase"] = phase
        result["blocked_production_network_attempts"] = network_attempts
        result["warnings"].extend(str(w.message) for w in caught)
        if payload:
            if config['pathway']['backend']=='cst':
                recorded=evidence(payload, datasets, observed, rendered)
            else:
                from validation.web_backend import web_evidence
                recorded=web_evidence(payload,datasets,observed,rendered,config['pathway']['backend'])
            write_json(out / "evidence.json", recorded)
        (out / "execution.log").write_text(stream.getvalue(), encoding="utf-8")
        write_json(out / "manifest.json", manifest(config, resources))
        write_json(out / "run.json", result)
    return result
