"""Browser checks for label colors that follow the fold change (docs/label_color_thresholds_plan.md).

Part 1 renders real pathway pages (WikiPathways-style payload and a Kinase-Substrate payload) with
chosen settings and reads the label colors the production viewer code draws.
Part 2 drives the Settings tab's "Label colors" block in the running app.

Usage: python validation/check_label_color_rules_ui.py [output_dir]
"""
import contextlib
import copy
import io
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

WHITE = "#ffffff"
RULES = {"rules": [{"value": -1.6, "color": WHITE}], "protein": True, "metabolite": True}
FIXED_RED = "#ff0000"


def _chrome():
    from validation.check_input_species_ui import _chrome_path
    return _chrome_path()


def _web_payload():
    """The synthetic WikiPathways pathway: protein Alpha has fold changes 1 (comparison 1) and -2 (comparison 2)."""
    from validation.check_multi_ptm_backends import build_web, datasets
    with contextlib.redirect_stdout(io.StringIO()):
        _processor, payload, _configs = build_web(datasets(), backend="wikipathways")
    payload["_bookmark_key"] = "web"
    payload["compound_data"] = [
        # A WikiPathways metabolite with its label inside the node, and a KEGG-style circle labelled below.
        {"x": 420, "y": 120, "width": 70, "height": 22, "label": "Glucose", "original_wiki_shape": "rectangle",
         "fold_change_1": 1.0, "fold_change_2": -2.0},
        {"x": 420, "y": 220, "width": 14, "height": 14, "label": "Lactate", "kegg_compound": "cpd:C00186",
         "fold_change_1": 1.0, "fold_change_2": -2.0},
    ]
    return payload


def _render_web(payload, settings, script):
    """Render the payload with the given settings and return what the page script reports."""
    from playwright.sync_api import sync_playwright
    from MapKinase_WebApp.m3_svg_viewer import create_pathway_svg
    from validation.web_backend import SVGJS_FILE
    payload = copy.deepcopy(payload)
    payload.setdefault("general_data", {}).setdefault("settings", {}).update(settings)
    payload["_color_preview_override"] = {}
    with contextlib.redirect_stdout(io.StringIO()):
        markup = str(create_pathway_svg(payload))
    shiny = "<script>window.Shiny={setInputValue(){},addCustomMessageHandler(){}};</script>"
    document = '<!doctype html><html><head><meta charset="utf-8"></head><body>' + shiny + markup + "</body></html>"
    errors = []
    with sync_playwright() as playwright:
        browser = playwright.chromium.launch(headless=True, executable_path=_chrome())
        try:
            page = browser.new_page(viewport={"width": 1200, "height": 900})
            page.on("pageerror", lambda error: errors.append(str(error)))

            def route(request):
                url = request.request.url
                if url == "http://validation.invalid/viewer.html":
                    request.fulfill(body=document, content_type="text/html")
                elif url.endswith("/svg.js/3.2.0/svg.min.js"):
                    request.fulfill(path=str(SVGJS_FILE), content_type="application/javascript")
                else:
                    request.abort()
            page.route("**/*", route)
            page.goto("http://validation.invalid/viewer.html")
            page.wait_for_function("() => document.querySelector('[data-type=prot-box]') && window.__mkViewerControls?.web", timeout=20000)
            result = page.evaluate(script)
        finally:
            browser.close()
    if errors:
        raise RuntimeError("Browser errors: " + "; ".join(errors))
    return result


READ_LABELS = """async () => {
    const canvas = document.querySelector('#svgCanvas');
    const proteinLabel = () => Array.from(canvas.querySelectorAll('[data-type="prot-label"]')).find(el => el.textContent === 'Alpha');
    const compoundLabel = (name) => Array.from(canvas.querySelectorAll('[data-type="compound-label"]')).find(el => el.textContent === name);
    const read = () => ({protein: proteinLabel()?.getAttribute('fill'), wiki: compoundLabel('Glucose')?.getAttribute('fill'),
                         kegg: compoundLabel('Lactate')?.getAttribute('fill')});
    const frame = () => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    const result = {drawn: read()};
    const api = window.__mkViewerControls.web;
    api.applyAppearance({protein_text: '#ff0000', protein_text_enabled: true, metabolite_text: '#ff0000', metabolite_text_enabled: true});
    await frame();
    result.fixed = read();
    api.applyAppearance({});
    await frame();
    result.unfixed = read();
    return result;
}"""


def _web_checks(checks):
    payload = _web_payload()
    base = {"label_color_rules": RULES, "temporal_mode": False, "input_layout": "basic"}
    on = _render_web({**payload, "_active_fc_index": 2}, base, READ_LABELS)
    checks.append(("Protein at -2 gets the white label for a <= -1.6 threshold", on["drawn"]["protein"], WHITE))
    checks.append(("WikiPathways metabolite at -2 inside its node gets the white label", on["drawn"]["wiki"], WHITE))
    checks.append(("KEGG metabolite labelled below its circle keeps its color", on["drawn"]["kegg"], "#000000"))
    checks.append(("More popup Fixed color overrides the threshold color", (on["fixed"]["protein"], on["fixed"]["wiki"]), (FIXED_RED, FIXED_RED)))
    checks.append(("Turning Fixed color off restores the threshold color", (on["unfixed"]["protein"], on["unfixed"]["wiki"]), (WHITE, WHITE)))

    other = _render_web({**payload, "_active_fc_index": 1}, base, READ_LABELS)
    checks.append(("A fold change of 1 on the page's comparison keeps default labels", (other["drawn"]["protein"], other["drawn"]["wiki"]), ("#000000", "#000000")))

    none = _render_web({**payload, "_active_fc_index": 2}, {**base, "label_color_rules": {"rules": []}}, READ_LABELS)
    checks.append(("No thresholds (the default) keeps default labels", (none["drawn"]["protein"], none["drawn"]["wiki"]), ("#000000", "#000000")))

    multi = _render_web({**payload, "_active_fc_index": 2}, {**base, "temporal_mode": True}, READ_LABELS)
    checks.append(("Multi-Comparison Mode ignores the thresholds for split nodes", (multi["drawn"]["protein"], multi["drawn"]["wiki"]), ("#000000", "#000000")))

    # Like Aldehoff: proteins have several comparisons, the metabolite dataset only one.
    single = copy.deepcopy(payload)
    for compound in single["compound_data"]:
        compound.pop("fold_change_1", None)
    single_multi = _render_web({**single, "_active_fc_index": 1}, {**base, "temporal_mode": True}, READ_LABELS)
    checks.append(("Multi-Comparison Mode: a single-comparison metabolite still gets the white label",
                   (single_multi["drawn"]["protein"], single_multi["drawn"]["wiki"], single_multi["drawn"]["kegg"]), ("#000000", WHITE, "#000000")))
    checks.append(("Multi-Comparison Mode: Fixed color still overrides it", single_multi["fixed"]["wiki"], FIXED_RED))
    # The reverse: one protein comparison, several metabolite comparisons.
    reverse = copy.deepcopy(payload)
    for protein in reverse["protein_data"].values():
        for key in [k for k in protein if k.endswith("_2")]:
            protein.pop(key)
        protein["fold_change_1"] = -2.0
    reverse_multi = _render_web({**reverse, "_active_fc_index": 1}, {**base, "temporal_mode": True, "main_columns": ["C:A"]}, READ_LABELS)
    checks.append(("Multi-Comparison Mode: a single-comparison protein gets the white label, split metabolites don't",
                   (reverse_multi["drawn"]["protein"], reverse_multi["drawn"]["wiki"]), (WHITE, "#000000")))
    single_off = _render_web({**single, "_active_fc_index": 1},
                             {**base, "temporal_mode": True, "label_color_rules": {**RULES, "metabolite": False}}, READ_LABELS)
    checks.append(("Multi-Comparison Mode: unchecking Metabolite labels keeps it default", single_off["drawn"]["wiki"], "#000000"))

    metabolite_only = _render_web({**payload, "_active_fc_index": 2},
                                  {**base, "label_color_rules": {**RULES, "protein": False}}, READ_LABELS)
    checks.append(("Unchecking Protein labels leaves proteins default and metabolites white",
                   (metabolite_only["drawn"]["protein"], metabolite_only["drawn"]["wiki"]), ("#000000", WHITE)))

    static = copy.deepcopy(payload)
    static["_active_fc_index"] = 2
    for protein in static["protein_data"].values():
        protein["significance_state_2"] = "not_significant"
    static["compound_data"][0]["significance_state_2"] = "significant"
    result = _render_web(static, {**base, "input_layout": "static_significance"}, READ_LABELS)
    checks.append(("Static Significance changes only significant nodes", (result["drawn"]["protein"], result["drawn"]["wiki"]), ("#000000", WHITE)))


CST_READ = """async () => {
    const labels = () => Array.from(document.querySelectorAll('.cst-viewer-overlay-svg .cst-protein-oval-label'));
    const read = () => labels().map(el => ({text: el.textContent, fill: getComputedStyle(el).fill}));
    const frame = () => new Promise(resolve => requestAnimationFrame(() => requestAnimationFrame(resolve)));
    const result = {drawn: read()};
    const api = Object.values(window.__mkCstViewerControls || {}).find(item => item && typeof item.applyAppearance === 'function');
    api.applyAppearance({protein_text: '#ff0000', protein_text_enabled: true});
    await frame();
    result.fixed = read();
    api.applyAppearance({});
    await frame();
    result.unfixed = read();
    return result;
}"""


def _cst_checks(checks, output):
    from validation.check_multi_ptm_backends import build_cst, datasets
    from validation.runner import browser_capture
    from MapKinase_WebApp.m7_cst_viewer import create_cst_pathway_viewer
    with contextlib.redirect_stdout(io.StringIO()):
        payload = build_cst(datasets())
    results = {}
    for name, rules in (("with_rules", RULES), ("without_rules", {"rules": []})):
        case = dict(payload, _active_fc_index=2, label_color_rules=rules)
        out = output / f"cst-{name}"
        out.mkdir(parents=True, exist_ok=True)
        with contextlib.redirect_stdout(io.StringIO()):
            markup = str(create_cst_pathway_viewer(case, export_key="validation"))
            browser_capture(markup, {"browser": {"executable": _chrome()}}, out, [],
                            interaction=lambda page, _state, name=name: results.__setitem__(name, page.evaluate(CST_READ)))
    alpha = lambda key, phase: next((item["fill"] for item in results[key][phase] if item["text"] == "Alpha"), None)
    white, red, default = "rgb(255, 255, 255)", "rgb(255, 0, 0)", alpha("without_rules", "drawn")
    checks.append(("Kinase-Substrate protein at -2 gets the white label", alpha("with_rules", "drawn"), white))
    checks.append(("Kinase-Substrate: Fixed color overrides the threshold color", alpha("with_rules", "fixed"), red))
    checks.append(("Kinase-Substrate: Fixed color off restores the threshold color", alpha("with_rules", "unfixed"), white))
    checks.append(("Kinase-Substrate without thresholds keeps its default label color", default not in (None, white), True))


def _settings_checks(checks, output):
    """Drive the Settings tab block in the running app."""
    import requests
    from playwright.sync_api import expect, sync_playwright
    from validation.check_input_species_ui import _free_port
    port = _free_port()
    log_path = output / "app.log"
    with log_path.open("w", encoding="utf-8") as log:
        process = subprocess.Popen([sys.executable, "app.py"], cwd=ROOT, env=dict(os.environ, M5_PORT=str(port), PYTHONUNBUFFERED="1"),
                                   stdout=log, stderr=subprocess.STDOUT)
    errors = []
    try:
        deadline = time.monotonic() + 60
        while time.monotonic() < deadline:
            if process.poll() is not None:
                raise RuntimeError(log_path.read_text(encoding="utf-8")[-4000:])
            try:
                if requests.get(f"http://127.0.0.1:{port}", timeout=1).status_code == 200:
                    break
            except requests.RequestException:
                time.sleep(.25)
        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(headless=True, executable_path=_chrome())
            page = browser.new_page(viewport={"width": 1440, "height": 1100})
            page.on("pageerror", lambda error: errors.append(str(error)))
            page.goto(f"http://127.0.0.1:{port}", wait_until="domcontentloaded")
            # The other tabs unlock after a run.
            page.get_by_text("Input", exact=True).first.click()
            page.locator("input[name='input_mode'][value='examples']").check()
            page.locator("#input_example").select_option("gassaway")
            expect(page.locator("#input_run_pipeline")).to_be_enabled(timeout=30000)
            page.locator("#input_run_pipeline").click()
            expect(page.locator(".input-run-status")).to_contain_text("Navigation unlocked", timeout=180000)
            page.locator('#bookmark_selector a[data-value="settings"]').click()
            block = page.locator("#mk_label_rules")
            block.scroll_into_view_if_needed()
            expect(block.locator("#mk_label_rules_empty")).to_be_visible(timeout=20000)
            checks.append(("Starts with no thresholds", block.locator(".mk-label-rules-tag").count(), 0))
            block.locator("#mk_label_rules_add").click()
            tag = block.locator(".mk-label-rules-tag").first
            checks.append(("First threshold lands at 80% of the negative end", tag.get_attribute("aria-valuenow"), "-1.6"))
            checks.append(("Its row reads <= with a white label color",
                           (block.locator(".mk-label-rules-when").first.inner_text().strip(), block.locator(".mk-label-rules-picker").first.input_value()),
                           ("Fold change ≤", WHITE)))
            tag.press("ArrowLeft")
            checks.append(("Arrow keys step the tag by 0.1", block.locator(".mk-label-rules-tag").first.get_attribute("aria-valuenow"), "-1.7"))
            value_box = block.locator(".mk-label-rules-value").first
            value_box.fill("-1.2")
            value_box.dispatch_event("change")
            checks.append(("Typing a value moves the tag", block.locator(".mk-label-rules-tag").first.get_attribute("aria-valuenow"), "-1.2"))
            scale = block.locator("#mk_label_rules_scale").bounding_box()
            tag_box = block.locator(".mk-label-rules-tag").first.bounding_box()
            page.mouse.move(tag_box["x"] + tag_box["width"] / 2, tag_box["y"] + tag_box["height"] / 2)
            page.mouse.down()
            page.mouse.move(scale["x"] + scale["width"] * 0.1, tag_box["y"] + tag_box["height"] / 2, steps=8)
            page.mouse.up()
            checks.append(("Dragging moves the tag along the gradient's range", block.locator(".mk-label-rules-tag").first.get_attribute("aria-valuenow"), "-1.6"))
            block.locator("#mk_label_rules_add").click()
            checks.append(("Second threshold goes on the positive side", block.locator(".mk-label-rules-tag").nth(1).get_attribute("aria-valuenow"), "1.6"))
            checks.append(("Unapplied changes are flagged", block.locator("#mk_label_rules_pending").is_visible(), True))
            block.locator(".mk-label-rules-tag").nth(1).press("Delete")
            checks.append(("Delete removes a focused tag", block.locator(".mk-label-rules-tag").count(), 1))
            block.locator("#settings_apply_label_colors").click()
            expect(page.locator("#settings_apply_label_colors_success")).to_have_attribute("aria-hidden", "false", timeout=10000)
            saved = json.loads(page.locator("#settings_label_color_rules_json").input_value())
            checks.append(("Apply saves the thresholds", saved, {"rules": [{"value": -1.6, "color": WHITE}], "protein": True, "metabolite": True}))
            checks.append(("Applied changes are no longer flagged", block.locator("#mk_label_rules_pending").is_visible(), False))
            # The open Figure pathway is re-rendered with the applied thresholds.
            page.locator('#bookmark_selector a[data-value="figure"]').click()
            selector = '#figure_pathway_preview [id="pathway-data"]'
            page.locator(selector).wait_for(state="attached", timeout=30000)
            try:
                page.wait_for_function("""(selector) => {
                    const text = document.querySelector(selector)?.textContent;
                    return !!text && (JSON.parse(text).general_data.settings.label_color_rules?.rules || []).length === 1;
                }""", arg=selector, timeout=30000)
            except Exception:
                settings_now = json.loads(page.locator(selector).text_content() or "{}").get("general_data", {}).get("settings", {})
                raise RuntimeError("Figure settings after Apply: label_color_rules=%r, keys=%r, persist=%r" % (
                    settings_now.get("label_color_rules"), sorted(settings_now)[:80],
                    json.loads(page.locator(selector).text_content() or "{}").get("_persist_token")))
            figure_rules = json.loads(page.locator(selector).text_content())["general_data"]["settings"]["label_color_rules"]
            checks.append(("Apply re-renders open pathways with the thresholds", figure_rules["rules"], [{"value": -1.6, "color": WHITE}]))
            page.locator('#bookmark_selector a[data-value="settings"]').click()
            page.locator("#settings_gradient_preset").select_option("red_blue")
            checks.append(("Changing the gradient keeps the thresholds", block.locator(".mk-label-rules-tag").first.get_attribute("aria-valuenow"), "-1.6"))
            block.screenshot(path=str(output / "settings_block.png"))
            # Last, because switching the mode clears the run's results.
            page.locator("#settings_temporal_mode").check()
            checks.append(("Multi-Comparison Mode locks only the Protein option and explains why",
                           (block.locator("#mk_label_rules_multi_note").is_visible(), block.locator("#mk_label_rules_protein").is_disabled(),
                            block.locator("#mk_label_rules_protein").is_checked(), block.locator("#mk_label_rules_metabolite").is_disabled(),
                            block.locator("#mk_label_rules_add").is_disabled()), (True, True, True, False, False)))
            checks.append(("Hovering the locked Protein option explains why",
                           "Multi-Comparison Mode" in (block.locator("label:has(#mk_label_rules_protein)").get_attribute("title") or ""), True))
            block.screenshot(path=str(output / "settings_block_multi_comparison.png"))
            # The same message the server sends after a run, for data shaped the other way round, then both split.
            send_counts = "counts => window.Shiny.shinyapp.dispatchMessage(JSON.stringify({custom: {mk_label_rules_comparisons: counts}}))"
            page.evaluate(send_counts, {"protein": 1, "metabolite": 3})
            checks.append(("Reversed data locks Metabolite instead of Protein",
                           (block.locator("#mk_label_rules_protein").is_disabled(), block.locator("#mk_label_rules_metabolite").is_disabled(),
                            "3 comparisons" in (block.locator("label:has(#mk_label_rules_metabolite)").get_attribute("title") or "")), (False, True, True)))
            block.screenshot(path=str(output / "settings_block_multi_comparison_reversed.png"))
            page.evaluate(send_counts, {"protein": 3, "metabolite": 2})
            checks.append(("Both split locks both and says labels keep their color",
                           (block.locator("#mk_label_rules_protein").is_disabled(), block.locator("#mk_label_rules_metabolite").is_disabled(),
                            "both" in block.locator("#mk_label_rules_multi_note").inner_text()), (True, True, True)))
            page.evaluate(send_counts, {"protein": 3, "metabolite": 0})
            page.locator("#settings_temporal_mode").uncheck()
            checks.append(("Turning it off unlocks Protein and keeps the threshold",
                           (block.locator("#mk_label_rules_multi_note").is_visible(), block.locator("#mk_label_rules_protein").is_disabled(),
                            block.locator(".mk-label-rules-tag").count(),
                            block.locator("label:has(#mk_label_rules_protein)").get_attribute("title")), (False, False, 1, None)))
            browser.close()
    finally:
        process.terminate()
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()
    if errors:
        raise RuntimeError("Browser errors: " + "; ".join(errors))


def main():
    output = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "validation_artifacts" / "label-color-rules"
    output.mkdir(parents=True, exist_ok=True)
    checks = []
    failures = []
    for part in (lambda: _web_checks(checks), lambda: _cst_checks(checks, output), lambda: _settings_checks(checks, output)):
        try:
            part()
        except Exception as exc:  # report every part, then fail
            failures.append(f"{type(exc).__name__}: {exc}")
    results = [{"check": name, "actual": actual, "expected": expected, "passed": actual == expected} for name, actual, expected in checks]
    status = "PASS" if not failures and all(item["passed"] for item in results) else "FAIL"
    summary = {"status": status, "checks": results, "errors": failures}
    (output / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    for item in results:
        print(("PASS " if item["passed"] else "FAIL ") + item["check"] + ("" if item["passed"] else f"  (got {item['actual']!r}, expected {item['expected']!r})"))
    for failure in failures:
        print("ERROR " + failure)
    print(status)
    return 0 if status == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
