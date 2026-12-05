"""Exercise selected-species exclusion messaging through the live Input screen."""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import socket
import subprocess
import sys
import tempfile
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
        shutil.which("chrome"),
        shutil.which("msedge"),
        os.path.join(os.environ.get("PROGRAMFILES", r"C:\Program Files"), "Google", "Chrome", "Application", "chrome.exe"),
        os.path.join(os.environ.get("PROGRAMFILES(X86)", r"C:\Program Files (x86)"), "Microsoft", "Edge", "Application", "msedge.exe"),
    ]
    return next((candidate for candidate in candidates if candidate and Path(candidate).is_file()), None)


def run(output: Path) -> dict:
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    result = {
        "test_id": "IN-UI-001.species-exclusion-warning",
        "reviewer_references": ["R2.M7"],
        "classification": "correctness",
        "status": "ERROR",
        "fixture": "two protein rows: one mouse accession and one human-only accession",
        "expected": "Input page suppresses the organism warning at exactly 50% unmatched IDs.",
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

    fixture = output / "mixed_species_protein.csv"
    fixture.write_text(
        "UniProt,Gene,C:A\nP00015,MouseControl,1\nP00156,HumanExcluded,2\n",
        encoding="utf-8",
    )
    port = _free_port()
    env = os.environ.copy()
    env["M5_PORT"] = str(port)
    log_path = output / "app.log"
    process = None
    try:
        with log_path.open("w", encoding="utf-8") as log:
            process = subprocess.Popen(
                [sys.executable, "app.py"], cwd=ROOT, env=env,
                stdout=log, stderr=subprocess.STDOUT,
            )
        from playwright.sync_api import sync_playwright

        base_url = f"http://127.0.0.1:{port}"
        import requests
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
            page.goto(base_url, wait_until="domcontentloaded", timeout=30000)
            page.get_by_text("Input", exact=True).first.click()
            page.locator("#input_protein_upload").wait_for(state="attached", timeout=15000)
            user_mode = page.locator("input[name='input_mode'][value='user']")
            if user_mode.count() and not user_mode.is_checked():
                user_mode.check(force=True)
                page.wait_for_timeout(500)
            page.locator("#input_species").select_option("mouse")
            page.wait_for_timeout(700)
            with page.expect_response(lambda response: "/upload/" in response.url, timeout=20000):
                page.locator("#input_protein_upload").set_input_files(str(fixture))
            page.locator("select[id^='map_category_'][id$='_protein_comparison']").evaluate(
                "element => element.selectize.setValue(['2'])")
            page.locator("#map_build_alignment").click()
            page.locator("#map_apply").click()
            page.wait_for_function(
                "document.querySelector('.input-run-status')?.innerText.toLowerCase().includes('validation complete')",
                timeout=30000,
            )
            page.wait_for_function(
                "document.querySelector('#input_run_pipeline') && !document.querySelector('#input_run_pipeline').disabled",
                timeout=15000,
            )
            # Shiny's event channel is used to avoid the application's busy overlay
            # intercepting the pointer; the same production Run input handler executes.
            page.evaluate("Shiny.setInputValue('input_run_pipeline', Date.now(), {priority:'event'})")
            page.wait_for_function(
                "document.querySelector('.input-run-status')?.innerText.includes('run complete')",
                timeout=90000,
            )
            page.wait_for_timeout(500)
            warning = page.locator("#input_species_filter_warning").inner_text().strip()
            warning_visible = page.locator("#input_species_filter_warning").is_visible()
            status = page.locator(".input-run-status").inner_text().strip()
            screenshot = output / "input_after_run.png"
            page.screenshot(path=str(screenshot), full_page=True)
            browser.close()

        result["actual"] = {"warning": warning, "warning_visible": warning_visible, "run_status": status}
        result["assertions"] = [
            {"name": "Run completed", "actual": status, "expected": "User mode: run complete. Navigation unlocked.", "passed": "run complete" in status.lower()},
            {"name": "Species warning is suppressed at 50%", "actual": warning, "expected": "", "passed": warning == ""},
        ]
        result["status"] = "PASS" if all(item["passed"] for item in result["assertions"]) else "FAIL"
        result["artifacts"] = {"screenshot": str(screenshot), "application_log": str(log_path), "fixture": str(fixture)}
    except Exception as exc:
        try:
            if "page" in locals():
                page.screenshot(path=str(output / "input_error.png"), full_page=True)
        except Exception:
            pass
        result.update(status="ERROR", reason=str(exc), traceback=traceback.format_exc())
        result["artifacts"] = {"application_log": str(log_path), "fixture": str(fixture), "screenshot": str(output / "input_error.png")}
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
    target = Path(output) if output else ROOT / "validation_artifacts" / "input-species-ui"
    result = run(target)
    print(f"{result['test_id']}: {result['status']}", flush=True)
    return 0 if result["status"] == "PASS" else 2 if result["status"] in {"ERROR", "BLOCKED"} else 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1] if len(sys.argv) > 1 else None))
