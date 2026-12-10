"""Browser proof that More edits its preview before applying viewer styles."""
from pathlib import Path
import contextlib
import io
import shutil
import sys
import traceback

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from MapKinase_WebApp.m5_main_ui import _appearance_editor
from validation.runner import write_json


def _browser_path():
    candidates = [
        shutil.which("chrome"), shutil.which("msedge"),
        r"C:\Program Files\Google\Chrome\Application\chrome.exe",
        r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe",
    ]
    return next((path for path in candidates if path and Path(path).is_file()), None)


def _check_real_svg_api(output: Path):
    from validation.check_multi_ptm_backends import build_web, datasets
    from validation.web_backend import capture_web
    from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg

    with contextlib.redirect_stdout(io.StringIO()):
        _processor, payload, _configs = build_web(datasets(), backend="kegg")
    payload["_bookmark_key"] = "web"
    before_after = {}

    def apply_and_capture(page, _state):
        value = page.evaluate("""async () => {
            const canvas=document.querySelector('#svgCanvas');
            const box=canvas?.querySelector('[data-type="prot-box"]');
            const label=canvas?.querySelector('[data-type="prot-label"]');
            const ptm=canvas?.querySelector('[data-type="ptm-shape"]');
            const siteLabel=canvas?.querySelector('[data-type="ptm-label"][data-pos-key]');
            const api=window.__mkViewerControls && window.__mkViewerControls.web;
            const measurements=(record)=>Object.fromEntries(Object.entries(record).filter(([key])=>/^(outline_)?fold_change_[0-9]+$/.test(key)));
            const snapshotModel=()=>{
                const data=window.__mkExportSnapshotMap.web();
                return JSON.stringify({
                    proteins:Object.entries(data.protein_data).map(([id,protein])=>[id,measurements(protein),
                        Object.entries(protein.PTMs || {}).map(([key,ptm])=>[key,ptm.observation_id,ptm.dataset_id,ptm.label,measurements(ptm)])]),
                    boxes:data.protbox_data.map(box=>[box.protbox_id,box.selected_uniprot,box.proteins]),
                });
            };
            const modelBefore=snapshotModel();
            const before={width:Number(box?.getAttribute('width')),fontSize:Number(label?.getAttribute('font-size')),
                ptmRadius:Number(ptm?.getAttribute('r')),ptmSymbols:Array.from(canvas.querySelectorAll('[data-type="ptm-symbol"]')).map(el=>el.textContent),
                siteLabelKey:siteLabel?.getAttribute('data-pos-key'),siteLabelTransform:siteLabel?.getAttribute('transform'),
                ptmFills:Array.from(canvas.querySelectorAll('[data-type="ptm-shape"], [data-type="ptm-shape-segment"]')).map(el=>el.getAttribute('fill'))};
            if(!api || typeof api.applyAppearance!=='function') return {error:'appearance API is missing'};
            const applied=api.applyAppearance({protein_scale:150,protein_label_size:18,protein_label_font:'Georgia',
                protein_fill:'#ABCDEF',protein_fill_enabled:true,ptm_scale:150,ptm_label_size:12,
                ptm_label_offset:8,edge_width:5,edge_opacity:60});
            await new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
            const after={width:Number(box?.getAttribute('width')),fontSize:Number(label?.getAttribute('font-size')),
                fontFamily:label?.getAttribute('font-family'),ptmRadius:Number(ptm?.getAttribute('r')),
                siteLabelTransform:siteLabel?.getAttribute('transform'),
                proteinFill:box?.getAttribute('fill'),ptmSymbols:Array.from(canvas.querySelectorAll('[data-type="ptm-symbol"]')).map(el=>el.textContent),
                ptmFills:Array.from(canvas.querySelectorAll('[data-type="ptm-shape"], [data-type="ptm-shape-segment"]')).map(el=>el.getAttribute('fill')),
                modelUnchanged:snapshotModel()===modelBefore};
            const added=document.createElementNS('http://www.w3.org/2000/svg','rect');
            added.setAttribute('x','5');added.setAttribute('y','5');added.setAttribute('width','10');added.setAttribute('height','10');
            added.setAttribute('data-type','prot-box');added.setAttribute('data-id','appearance-test-new-node');added.setAttribute('fill','#FFFFFF');added.setAttribute('stroke','#000000');
            canvas.querySelector('svg')?.appendChild(added);
            await new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
            after.newNodeFill=added.getAttribute('fill');
            return {applied,before,after};
        }""")
        before_after.update(value)
        return value

    out = output / "real-svg-viewer"
    out.mkdir(parents=True, exist_ok=True)
    with contextlib.redirect_stdout(io.StringIO()):
        markup = create_pathway_svg(payload, show_kegg_bg=False)
        capture_web(str(markup), {"pathway": {"backend": "kegg"}, "browser": {"channel": "chrome"}},
                    out, [], interaction=apply_and_capture)
    if "error" in before_after:
        raise AssertionError(before_after["error"])
    result = {"before_after": before_after, "assertions": [
        {"name": "Real viewer protein box size changes after apply", "actual": before_after["after"]["width"] > before_after["before"]["width"], "expected": True},
        {"name": "Real viewer label typography changes after apply", "actual": (before_after["after"]["fontSize"], before_after["after"]["fontFamily"]), "expected": (18, "Georgia")},
        {"name": "Real viewer PTM shape size changes after apply", "actual": before_after["after"]["ptmRadius"] > before_after["before"]["ptmRadius"], "expected": True},
        {"name": "Real viewer separates PTM labels by their position", "actual": before_after["after"]["siteLabelTransform"] != before_after["before"]["siteLabelTransform"], "expected": True},
        {"name": "PTM signs and data-driven comparison fills are unchanged", "actual": (before_after["after"]["ptmSymbols"], before_after["after"]["ptmFills"]), "expected": (before_after["before"]["ptmSymbols"], before_after["before"]["ptmFills"])},
        {"name": "Nodes added after apply inherit active appearance", "actual": before_after["after"]["newNodeFill"], "expected": "#ABCDEF"},
        {"name": "Appearance update preserves measurements and protein/PTM identities", "actual": before_after["after"]["modelUnchanged"], "expected": True},
    ]}
    for assertion in result["assertions"]:
        assertion["passed"] = assertion["actual"] == assertion["expected"]
    from validation.check_multi_ptm_backends import build_cst, datasets
    from validation.runner import browser_capture
    from MapKinase_WebApp.m7_cst_viewer import create_cst_pathway_viewer
    with contextlib.redirect_stdout(io.StringIO()):
        cst_payload = build_cst(datasets())
    cst_result = {}

    def apply_and_capture_cst(page, _state):
        value = page.evaluate("""async () => {
            const root=document.querySelector('.cst-viewer-overlay-svg');
            const style=()=>{
                const shape=root?.querySelector('.cst-auto-ptm-circle');
                const label=root?.querySelector('.cst-auto-ptm-site-label');
                return {radius:Number(shape?.getAttribute('r')),fontSize:Number(label?.getAttribute('font-size')),
                    fontFamily:label?.getAttribute('font-family'),transform:label?.getAttribute('transform')};
            };
            const api=Object.values(window.__mkCstViewerControls || {}).find(item=>item && typeof item.applyAppearance==='function');
            const before=style();
            if(!api) return {error:'CST appearance API is missing'};
            const applied=api.applyAppearance({ptm_scale:150,ptm_label_size:14,ptm_label_font:'Georgia',ptm_label_offset:8});
            await new Promise(resolve=>requestAnimationFrame(()=>requestAnimationFrame(resolve)));
            return {applied,before,after:style()};
        }""")
        cst_result.update(value)
        return value

    cst_out = output / "real-cst-viewer"
    cst_out.mkdir(parents=True, exist_ok=True)
    with contextlib.redirect_stdout(io.StringIO()):
        cst_markup = create_cst_pathway_viewer(cst_payload, export_key="validation")
        browser_capture(str(cst_markup), {"browser": {"channel": "chrome"}}, cst_out, [], interaction=apply_and_capture_cst)
    if "error" in cst_result:
        raise AssertionError(cst_result["error"])
    cst_assertions = [
        {"name": "CST PTM size changes after apply", "actual": cst_result["after"]["radius"] > cst_result["before"]["radius"], "expected": True},
        {"name": "CST PTM label typography changes after apply", "actual": (cst_result["after"]["fontSize"], cst_result["after"]["fontFamily"]), "expected": (14, "Georgia")},
        {"name": "CST PTM label spacing changes after apply", "actual": cst_result["after"]["transform"] != cst_result["before"]["transform"], "expected": True},
    ]
    for assertion in cst_assertions:
        assertion["passed"] = assertion["actual"] == assertion["expected"]
    result["cst_before_after"] = cst_result
    result["assertions"].extend(cst_assertions)
    return result


def run(output: Path) -> dict:
    output = Path(output).resolve()
    output.mkdir(parents=True, exist_ok=True)
    record = {"test_id": "APPEARANCE-UI-001.preview-before-apply", "status": "ERROR", "assertions": [], "evidence": str(output)}
    browser_path = _browser_path()
    if not browser_path:
        record.update(status="BLOCKED", reason="Chrome or Edge is required for the appearance editor browser check.")
        write_json(output / "summary.json", {"tests": [record]})
        return record
    browser = None
    try:
        from playwright.sync_api import sync_playwright
        markup = _appearance_editor("figure", "figure_more", "figure_more_close").get_html_string()
        html = """<!doctype html><html><body><script>
            window.__appearanceApplyCalls=[];
            window.__mkViewerControls={figure:{applyAppearance(style){window.__appearanceApplyCalls.push(JSON.parse(JSON.stringify(style)));return true;}}};
        </script>""" + markup + "</body></html>"
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(headless=True, executable_path=browser_path)
            page = browser.new_page()
            page.on("pageerror", lambda error: record.setdefault("browser_errors", []).append(str(error)))
            page.set_content(html, wait_until="domcontentloaded")
            preview = page.frame_locator('[data-appearance-frame]')
            protein_shape = preview.locator('[data-type="prot-box"]')
            protein_label = preview.locator('[data-type="prot-label"]')
            ptm_shape = preview.locator('[data-type="ptm-shape"][data-pos-key="W1"]')
            ptm_label = preview.locator('[data-type="ptm-label"][data-pos-key="W1"]')
            ptm_icon = preview.locator('[data-type="ptm-symbol"]').first
            offset = page.locator('[data-appearance-key="ptm_label_offset"]')
            metabolite_shape = preview.locator('[data-type="compound"] [data-role="compound-shape"]')
            metabolite_label = preview.locator('[data-type="compound-label"]')
            protein_shape.wait_for(timeout=20000)
            page.wait_for_function("""() => {
                const frame=document.querySelector('[data-appearance-frame]');
                return frame?.contentWindow?.__mkAppearancePreviewReady === true;
            }""", timeout=20000)
            size = page.locator('[data-appearance-key="protein_label_size"]')
            record["default_protein_label_size"] = size.input_value()
            record["default_ptm_label_size"] = page.locator('[data-appearance-key="ptm_label_size"]').input_value()
            record["default_ptm_icon_size"] = page.locator('[data-appearance-key="ptm_symbol_size"]').input_value()
            size.evaluate("el => {el.value='18'; el.dispatchEvent(new Event('input',{bubbles:true}));}")
            page.wait_for_function("""() => {
                const frame=document.querySelector('[data-appearance-frame]');
                return frame?.contentDocument?.querySelector('[data-type="prot-label"]')?.getAttribute('font-size') === '18';
            }""", timeout=5000)
            record["preview_font_size_before_apply"] = protein_label.get_attribute("font-size")
            record["preview_protein_size"] = protein_shape.evaluate("el => [el.getAttribute('width'), el.getAttribute('height')]")
            record["preview_protein_label_center"] = protein_label.evaluate("el => {const b=el.getBBox(); return [Math.round((b.x+b.width/2)*10)/10,Math.round((b.y+b.height/2)*10)/10];}")
            box_center = protein_shape.evaluate("el => {const b=el.getBBox(); return [b.x+b.width/2,b.y+b.height/2];}")
            record["preview_ptm_geometry"] = ptm_shape.evaluate("el => [el.getAttribute('cx'), el.getAttribute('cy'), el.getAttribute('r')]")
            record["preview_ptm_site_anchor"] = ptm_label.evaluate("el => [el.getAttribute('x'), el.getAttribute('y'), el.getAttribute('text-anchor')]")
            record["preview_ptm_icon_center"] = ptm_icon.evaluate("el => {const b=el.getBBox(); return [Math.round((b.x+b.width/2)*10)/10,Math.round((b.y+b.height/2)*10)/10];}")
            record["preview_ptm_positions"] = preview.locator('[data-type="ptm-shape"]').evaluate_all("els => els.map(el => el.getAttribute('data-pos-key')).sort()")
            record["fill_controls_removed"] = page.locator('[data-appearance-key="protein_fill"],[data-appearance-key="ptm_fill"],[data-appearance-key="metabolite_fill"]').count()
            record["preview_metabolite_geometry"] = metabolite_shape.evaluate("el => [el.getAttribute('cx'), el.getAttribute('cy'), el.getAttribute('r')]")
            record["preview_metabolite_label_below"] = metabolite_label.evaluate("el => Number(el.getAttribute('y')) > Number(el.parentNode.querySelector('[data-role=\"compound-shape\"]').getAttribute('cy')) + Number(el.parentNode.querySelector('[data-role=\"compound-shape\"]').getAttribute('r'))")
            record["viewer_apply_calls_before_click"] = page.evaluate("window.__appearanceApplyCalls.length")
            offset.evaluate("el => {el.value='8'; el.dispatchEvent(new Event('input',{bubbles:true}));}")
            page.wait_for_function("""() => {
                const f=document.querySelector('[data-appearance-frame]');
                const labels=f?.contentDocument?.querySelectorAll('[data-type="ptm-label"]');
                return labels?.length===3 && [...labels].every(el => (el.getAttribute('transform')||'').includes('translate('));
            }""", timeout=5000)
            record["preview_ptm_label_offsets"] = preview.locator('[data-type="ptm-label"]').evaluate_all("els => Object.fromEntries(els.map(el => [el.getAttribute('data-pos-key'),el.getAttribute('transform')]))")
            calls_before = page.evaluate("window.__appearanceApplyCalls.length")
            page.locator("[data-appearance-apply]").click()
            record["viewer_apply_calls_after_click"] = page.evaluate("window.__appearanceApplyCalls.length")
            applied = page.evaluate("window.__appearanceApplyCalls.at(-1)")
            record["applied_font_size"] = applied.get("protein_label_size")
            record["applied_ptm_label_offset"] = applied.get("ptm_label_offset")
            page.locator('[data-reset-tab="ptm"]').click()
            record["reset_preview_ptm_offset"] = offset.input_value()
            record["reset_preview_ptm_transforms"] = preview.locator('[data-type="ptm-label"]').evaluate_all("els => els.map(el => el.getAttribute('transform'))")
            record["apply_calls_after_reset"] = page.evaluate("window.__appearanceApplyCalls.length")
            record["assertions"] = [
                {"name": "Mini preview updates immediately", "actual": record["preview_font_size_before_apply"], "expected": "18"},
                {"name": "Appearance editor starts with pathway defaults", "actual": (record["default_protein_label_size"], record["default_ptm_label_size"], record["default_ptm_icon_size"]), "expected": ("9", "6", "6")},
                {"name": "Protein uses actual pathway renderer dimensions", "actual": record["preview_protein_size"], "expected": ["46", "17"]},
                {"name": "Protein label is centered by the pathway renderer", "actual": all(abs(label - box) <= .5 for label, box in zip(record["preview_protein_label_center"], box_center)), "expected": True},
                {"name": "PTM uses actual pathway W1 geometry", "actual": record["preview_ptm_geometry"], "expected": ["41", "29", "5"]},
                {"name": "PTM site label uses W1 anchor coordinates", "actual": record["preview_ptm_site_anchor"], "expected": ["38", "27", "end"]},
                {"name": "PTM icon is centered in its shape", "actual": all(abs(icon - float(center)) <= .5 for icon, center in zip(record["preview_ptm_icon_center"], record["preview_ptm_geometry"][:2])), "expected": True},
                {"name": "Preview renders PTMs at W1, N3, and S3", "actual": record["preview_ptm_positions"], "expected": ["N3", "S3", "W1"]},
                {"name": "Fixed node fill controls are removed", "actual": record["fill_controls_removed"], "expected": 0},
                {"name": "Metabolite uses actual pathway node dimensions", "actual": record["preview_metabolite_geometry"], "expected": ["150", "33", "3.5"]},
                {"name": "Metabolite label is under its circle", "actual": record["preview_metabolite_label_below"], "expected": True},
                {"name": "Viewer is unchanged before explicit apply", "actual": record["viewer_apply_calls_before_click"], "expected": 0},
                {"name": "Apply button commits once", "actual": record["viewer_apply_calls_after_click"], "expected": 1},
                {"name": "Apply commits edited size", "actual": record["applied_font_size"], "expected": 18},
                {"name": "Label spacing applies by PTM side", "actual": record["preview_ptm_label_offsets"], "expected": {"W1": "translate(-8 0)", "N3": "translate(0 -8)", "S3": "translate(0 8)"}},
                {"name": "Apply commits PTM label spacing", "actual": record["applied_ptm_label_offset"], "expected": 8},
                {"name": "Reset updates spacing preview without applying", "actual": (record["reset_preview_ptm_offset"], record["reset_preview_ptm_transforms"], record["apply_calls_after_reset"]), "expected": ("0", [None, None, None], 1)},
            ]
        real_viewer = _check_real_svg_api(output)
        record["real_viewer"] = real_viewer
        record["assertions"].extend(real_viewer["assertions"])
        for item in record["assertions"]:
            item["passed"] = item["actual"] == item["expected"]
        record["status"] = "ERROR" if record.get("browser_errors") else "FAIL" if not all(item["passed"] for item in record["assertions"]) else "PASS"
    except Exception as exc:
        record.update(status="ERROR", reason=str(exc), traceback=traceback.format_exc())
    write_json(output / "summary.json", {"tests": [record]})
    return record


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = run(args.output)
    passed = sum(1 for item in result.get("assertions", []) if item.get("passed"))
    print(f"{result['test_id']}: {result['status']} ({passed}/{len(result.get('assertions', []))} assertions)")
