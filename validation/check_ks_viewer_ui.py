"""Headless end-to-end KS view using a synthetic, hand-authored relation."""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import time
import traceback

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from validation.runner import write_json


def _free_port() -> int:
    with socket.socket() as sock:
        sock.bind(("127.0.0.1", 0))
        return int(sock.getsockname()[1])


def _chrome_path() -> str | None:
    candidates = [
        shutil.which("chrome"), shutil.which("msedge"),
        os.path.join(os.environ.get("PROGRAMFILES", r"C:\Program Files"), "Google", "Chrome", "Application", "chrome.exe"),
        os.path.join(os.environ.get("PROGRAMFILES(X86)", r"C:\Program Files (x86)"), "Microsoft", "Edge", "Application", "msedge.exe"),
    ]
    return next((candidate for candidate in candidates if candidate and Path(candidate).is_file()), None)


def run(output: Path) -> dict:
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    fixture = ROOT / "validation/fixtures/ks_synthetic_provenance.json"
    protein = ROOT / "validation/fixtures/ks_protein.csv"
    ptm = ROOT / "validation/fixtures/ks_ptm.csv"
    log_path = output / "app.log"
    result = {
        "test_id": "KS-001.synthetic-viewer-composition",
        "reviewer_references": ["R2.M1"],
        "classification": "correctness",
        "status": "ERROR",
        "expected": {
            "selected_substrate": "TP53 site 10",
            "kinase": "MAPK1",
            "comparison_names": ["C:A", "C:B"],
            "ptm_values_by_named_comparison": [-3.0, 4.0],
            "relationship_count": 1,
        },
        "actual": None,
        "assertions": [],
        "evidence": str(output),
        "artifacts": {},
    }
    browser_path = _chrome_path()
    if not browser_path:
        result.update(status="BLOCKED", reason="No installed Chrome or Edge executable was found for headless browser rendering.")
        write_json(output / "summary.json", {"tests": [result]})
        return result

    port = _free_port()
    env = os.environ.copy()
    env["M5_PORT"] = str(port)
    env["MAPKINASE_KS_FIXTURE"] = str(fixture)
    process = None
    try:
        with log_path.open("w", encoding="utf-8") as log:
            process = subprocess.Popen(
                [sys.executable, str(ROOT / "validation/ks_app_bootstrap.py")],
                cwd=ROOT, env=env, stdout=log, stderr=subprocess.STDOUT,
            )
        from playwright.sync_api import sync_playwright
        import requests

        base_url = f"http://127.0.0.1:{port}"
        deadline = time.monotonic() + 45
        while time.monotonic() < deadline:
            if process.poll() is not None:
                raise RuntimeError(f"Application exited during startup with code {process.returncode}.")
            try:
                if requests.get(base_url, timeout=1).status_code == 200:
                    break
            except requests.RequestException:
                time.sleep(0.25)
        else:
            raise TimeoutError("Application did not become ready within 45 seconds.")

        with sync_playwright() as playwright:
            browser = playwright.chromium.launch(headless=True, executable_path=browser_path)
            page = browser.new_page()
            page.on("pageerror", lambda error: result.setdefault("browser_errors", []).append(str(error)))
            page.on("console", lambda message: result.setdefault("browser_console", []).append({"type": message.type, "text": message.text}) if message.type == "error" else None)
            page.goto(base_url, wait_until="domcontentloaded", timeout=30000)
            page.get_by_text("Input", exact=True).first.click()
            page.locator("#input_protein_upload").wait_for(state="attached", timeout=15000)
            page.locator("#input_species").select_option("human")
            page.wait_for_timeout(500)
            with page.expect_response(lambda response: "/upload/" in response.url, timeout=20000):
                page.locator("#input_protein_upload").set_input_files(str(protein))
            page.wait_for_function(
                "document.querySelector('#map_file_protein')?.innerText.includes('ks_protein.csv')",
                timeout=30000,
            )
            with page.expect_response(lambda response: "/upload/" in response.url, timeout=20000):
                page.locator("#input_ptm_upload").set_input_files(str(ptm))
            page.wait_for_function("document.querySelector('#map_file_ptm')?.innerText.includes('ks_ptm.csv')", timeout=30000)
            for role, indexes in (("protein", ["2", "3"]), ("ptm", ["2", "3"])):
                page.locator(f"select[id^='map_category_'][id$='_{role}_comparison']").evaluate(
                    "(element, values) => element.selectize.setValue(values)", indexes)
            page.locator("#map_build_alignment").click()
            page.locator("#map_apply").wait_for(state="visible", timeout=15000)
            page.locator("#map_apply").click()
            page.wait_for_function(
                "document.querySelector('#input_run_pipeline') && !document.querySelector('#input_run_pipeline').disabled",
                timeout=15000,
            )
            page.evaluate("Shiny.setInputValue('input_run_pipeline', Date.now(), {priority:'event'})")
            page.wait_for_function(
                "document.querySelector('.input-run-status')?.innerText.includes('run complete')",
                timeout=90000,
            )
            page.get_by_text("Kinase-Substrate", exact=True).first.click()
            table = page.locator("#ks_ks_table")
            table.wait_for(state="visible", timeout=20000)
            page.wait_for_function(
                "document.querySelector('#ks_ks_table tbody tr')?.innerText.includes('TP53')",
                timeout=30000,
            )
            table_row = page.locator("#ks_ks_table tbody tr").first
            table_text = table_row.inner_text()
            table_row.click()
            page.wait_for_function(
                "document.querySelector('#ks_status_message')?.innerText.includes('Loaded PTM')",
                timeout=30000,
            )
            # m3_svg_viewer intentionally delays SVG initialization until local
            # assets settle. Wait on the production canvas rather than assuming
            # a short fixed delay means its scheduled initializer has run.
            page.wait_for_function(
                "document.querySelectorAll('#svgCanvas svg').length > 0",
                timeout=15000,
            )
            view_status = page.locator("#ks_status_message").inner_text().strip()
            viewer_snapshot = page.evaluate("""() => {
                const map=window.__mkExportSnapshotMap||{};
                const snapshots={};
                for (const [key, make] of Object.entries(map)) {
                    try { snapshots[key]=make(); } catch (error) { snapshots[key]={error:String(error)}; }
                }
                return snapshots;
            }""")
            keyboard_move = {"available": False, "elements": []}
            protbox_with_ptm = page.evaluate("""() => {
                const canvas = document.querySelector('#svgCanvas svg');
                if (!canvas) return null;
                for (const box of canvas.querySelectorAll('[data-type="prot-box"]')) {
                    const id = box.getAttribute('data-id');
                    const attached = Array.from(canvas.querySelectorAll(`[data-protbox-id="${CSS.escape(id)}"]`));
                    if (attached.some(el => el.getAttribute('data-type') === 'ptm-shape') &&
                        attached.some(el => el.getAttribute('data-type') === 'ptm-label')) return id;
                }
                return null;
            }""")
            if protbox_with_ptm:
                box_locator = page.locator(f'[data-type="prot-box"][data-id="{protbox_with_ptm}"]')
                box_locator.click()
                keyboard_move["before"] = page.evaluate("""(boxId) => {
                    const canvas = document.querySelector('#svgCanvas svg');
                    const box = canvas?.querySelector(`[data-type="prot-box"][data-id="${CSS.escape(boxId)}"]`);
                    if (!box) return null;
                    const read = (el) => {
                        const type = el.getAttribute('data-type') || '';
                        const bounds = el.getBoundingClientRect();
                        return {
                            id: el.getAttribute('data-id') || type,
                            type,
                            x: bounds.left + bounds.width / 2,
                            y: bounds.top + bounds.height / 2
                        };
                    };
                    const owned = Array.from(canvas.querySelectorAll(`[data-protbox-id="${CSS.escape(boxId)}"]`))
                        .filter(el => ['prot-label', 'ptm-shape', 'ptm-label', 'ptm-symbol', 'ptm-shape-segment', 'ptm-shape-outline'].includes(el.getAttribute('data-type')));
                    const shapeIds = owned.filter(el => el.getAttribute('data-type') === 'ptm-shape').map(el => el.getAttribute('data-id'));
                    const segments = shapeIds.flatMap(shapeId => Array.from(canvas.querySelectorAll(`[data-ptm-shape-id="${CSS.escape(shapeId)}"]`)));
                    const attached = Array.from(new Set([...owned, ...segments]));
                    return { box: read(box), attached: attached.map(read) };
                }""", protbox_with_ptm)
                page.keyboard.press('ArrowRight')
                page.wait_for_timeout(100)
                keyboard_move["after"] = page.evaluate("""(boxId) => {
                    const canvas = document.querySelector('#svgCanvas svg');
                    const box = canvas?.querySelector(`[data-type="prot-box"][data-id="${CSS.escape(boxId)}"]`);
                    if (!box) return null;
                    const read = (el) => {
                        const type = el.getAttribute('data-type') || '';
                        const bounds = el.getBoundingClientRect();
                        return {
                            id: el.getAttribute('data-id') || type,
                            type,
                            x: bounds.left + bounds.width / 2,
                            y: bounds.top + bounds.height / 2
                        };
                    };
                    const owned = Array.from(canvas.querySelectorAll(`[data-protbox-id="${CSS.escape(boxId)}"]`))
                        .filter(el => ['prot-label', 'ptm-shape', 'ptm-label', 'ptm-symbol', 'ptm-shape-segment', 'ptm-shape-outline'].includes(el.getAttribute('data-type')));
                    const shapeIds = owned.filter(el => el.getAttribute('data-type') === 'ptm-shape').map(el => el.getAttribute('data-id'));
                    const segments = shapeIds.flatMap(shapeId => Array.from(canvas.querySelectorAll(`[data-ptm-shape-id="${CSS.escape(shapeId)}"]`)));
                    const attached = Array.from(new Set([...owned, ...segments]));
                    return { box: read(box), attached: attached.map(read) };
                }""", protbox_with_ptm)
                before = keyboard_move.get("before") or {}
                after = keyboard_move.get("after") or {}
                box_before = before.get("box") or {}
                box_after = after.get("box") or {}
                dx = float(box_after.get("x", 0)) - float(box_before.get("x", 0))
                dy = float(box_after.get("y", 0)) - float(box_before.get("y", 0))
                prior_by_id = {item["id"]: item for item in before.get("attached", [])}
                keyboard_move["elements"] = []
                for item in after.get("attached", []):
                    prior = prior_by_id.get(item["id"])
                    if not prior:
                        continue
                    keyboard_move["elements"].append({
                        "id": item["id"], "type": item["type"],
                        "dx": round(float(item["x"]) - float(prior["x"]), 3),
                        "dy": round(float(item["y"]) - float(prior["y"]), 3),
                    })
                keyboard_move["available"] = bool(keyboard_move["elements"])
                moved_types = {item["type"] for item in keyboard_move["elements"]}
                keyboard_move["box_delta"] = {"dx": round(dx, 3), "dy": round(dy, 3)}
                keyboard_move["aligned"] = (
                    abs(dx) > 0 and abs(dy) < 0.1 and
                    "ptm-shape" in moved_types and "ptm-label" in moved_types and
                    all(abs(item["dx"] - dx) < 0.1 and abs(item["dy"] - dy) < 0.1 for item in keyboard_move["elements"])
                )
            result["keyboard_protbox_move"] = keyboard_move
            result["browser_runtime"] = page.evaluate("""() => {
                const canvas=document.getElementById('svgCanvas');
                const debug=document.getElementById('debug_json');
                return {
                    canvas_html_length: canvas?.innerHTML?.length ?? null,
                    canvas_child_tags: canvas ? Array.from(canvas.children).map(e=>e.tagName+':' +(e.id||e.getAttribute('class')||'')) : null,
                    svg_count: document.querySelectorAll('#svgCanvas svg').length,
                    initialize_svg_type: typeof window.initializeSvg,
                    safe_init_type: typeof window.__mkSafeInit,
                    debug_text: debug?.textContent || null,
                    rendered_text: canvas?.innerText || null
                };
            }""")
            screenshot = output / "kinase_substrate_view.png"
            page.screenshot(path=str(screenshot), full_page=True)
            browser.close()

        candidate = next((value for value in viewer_snapshot.values()
                          if isinstance(value, dict) and any(
                              str(item.get("protbox_id", "")).startswith("ks_")
                              for item in value.get("protbox_data", [])
                          )), None)
        result["actual"] = {
            "table_row": table_text,
            "viewer_status": view_status,
            "viewer_export": candidate,
        }
        names = (((candidate or {}).get("general_data") or {}).get("settings") or {}).get("main_columns")
        protein_data = (candidate or {}).get("protein_data") or {}
        ptm_records = protein_data.get("P04637", {}).get("PTMs") or {}
        ptm_entry = next(iter(ptm_records.values()), {}) if ptm_records else {}
        arrows = (candidate or {}).get("arrows") or []
        assertions = [
            {"name": "Selected PTM row is visible in the production KS table", "actual": table_text, "expected_contains": ["TP53", "10", "-3"], "passed": all(item in table_text for item in ["TP53", "10", "-3"])},
            {"name": "Production KS builder loaded the selected PTM and one synthetic kinase", "actual": view_status, "expected_contains": "Loaded PTM", "passed": "Loaded PTM" in view_status and "1 known kinase" in view_status},
            {"name": "Production renderer attached an SVG to the viewer canvas", "actual": (result.get("browser_runtime") or {}).get("svg_count"), "expected_minimum": 1, "passed": ((result.get("browser_runtime") or {}).get("svg_count") or 0) > 0},
            {"name": "Rendered SVG exposes both selected protein labels", "actual": (result.get("browser_runtime") or {}).get("rendered_text"), "expected_contains": ["TP53", "MAPK1"], "passed": all(label in ((result.get("browser_runtime") or {}).get("rendered_text") or "") for label in ["TP53", "MAPK1"])},
            {"name": "Viewer export preserves protein comparison names", "actual": names, "expected": ["C:A", "C:B"], "passed": names == ["C:A", "C:B"]},
            {"name": "Rendered KS payload includes exactly the synthetic kinase and substrate nodes", "actual": sorted(protein_data), "expected": ["P04637", "P28482"], "passed": sorted(protein_data) == ["P04637", "P28482"]},
            {"name": "PTM segments follow the named comparison order", "actual": [ptm_entry.get("fold_change_1"), ptm_entry.get("fold_change_2")], "expected": [-3.0, 4.0], "passed": [ptm_entry.get("fold_change_1"), ptm_entry.get("fold_change_2")] == [-3.0, 4.0]},
            {"name": "Viewer composition contains one kinase-substrate relationship", "actual": len(arrows), "expected": 1, "passed": len(arrows) == 1},
            {"name": "Keyboard arrow movement keeps the PTM body and labels aligned with the protein", "actual": keyboard_move, "expected": "all attached labels and PTM bodies move by the same screen-space delta as their protein box", "passed": bool(keyboard_move.get("aligned"))},
        ]
        result["assertions"] = assertions
        # A browser JavaScript exception is an execution error. It must not be
        # misreported as an assertion mismatch (or a pass based on server state).
        if result.get("browser_errors"):
            result["status"] = "ERROR"
            result["failure_kind"] = "execution"
            result["reason"] = "The production viewer raised browser JavaScript errors; its rendered graph could not be validated."
            result["unavailable_assertions"] = [
                "Viewer comparison legend and rendered node identities",
                "Rendered PTM segment values",
                "Rendered kinase-substrate relationship geometry",
            ]
        else:
            result["status"] = "PASS" if all(item["passed"] for item in assertions) else "FAIL"
            result["failure_kind"] = None if result["status"] == "PASS" else "correctness"
        result["evidence"] = str(output)
        result["artifacts"] = {"screenshot": str(screenshot), "application_log": str(log_path), "protein_fixture": str(protein), "ptm_fixture": str(ptm), "synthetic_mapping": str(fixture)}
    except Exception as exc:
        try:
            if "page" in locals():
                page.screenshot(path=str(output / "browser_error.png"), full_page=True)
        except Exception:
            pass
        result.update(status="ERROR", reason=str(exc), traceback=traceback.format_exc())
        result["artifacts"] = {"application_log": str(log_path), "screenshot": str(output / "browser_error.png")}
    finally:
        if process is not None and process.poll() is None:
            process.terminate()
            try:
                process.wait(timeout=10)
            except subprocess.TimeoutExpired:
                process.kill()
                process.wait(timeout=5)

    write_json(output / "summary.json", {"tests": [result]})
    return result


def main(output: str | Path | None = None) -> int:
    target = Path(output) if output else ROOT / "validation_artifacts" / "ks-viewer-ui"
    result = run(target)
    print(f"{result['test_id']}: {result['status']}", flush=True)
    return 0 if result["status"] == "PASS" else 2 if result["status"] in {"ERROR", "BLOCKED"} else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1] if len(sys.argv) > 1 else None))
